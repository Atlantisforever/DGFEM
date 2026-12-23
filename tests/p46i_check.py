"""Run the solver and compare actual VTK frames. See P46I.md for contact options."""
import argparse
import csv
import math
import re
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.util.numpy_support import vtk_to_numpy
from p46e_vtk import solve
from p46f_surface import choose, methods
from p46g_check import balance, capacity, close
import p46i
import p46g


def near(a,b,tol=2.e-10):
    x,y = np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    assert x.shape==y.shape
    err = float(np.max(abs(x-y)))
    assert err <= tol*max(1.,float(np.max(abs(y)))), (err,x.shape)
    return err


def motion(exe):
    frames = solve(exe,'travel',p46i.drive())
    assert len(frames)==1202
    x = np.array(frames[1,0]['xyz'])
    i = frames[1,0]['RigidReference'].index(1.)
    err = 0.
    for k,((s,j),f) in enumerate(sorted(frames.items())):
        t = j*.005 if s==1 else 1.+j*.007
        assert f['Frame']==[k] and f['Increment']==[j*(50 if s==1 else 70)]
        near(f['TimeValue'],[t])
        near(f['StepTime'],[t-(s-1)])
        u = [0.,-.01*min(t,.51),-.01*max(0.,t-1.)]
        near(f['U'][i],u)
        near(f['VR'][i],[0.,105.,0.])
        c,b = math.cos(105.*t),math.sin(105.*t)
        rot = np.array([[c,0.,b],[0.,1.,0.],[-b,0.,c]])
        err = max(err,near(f['xyz'],(x-x[i])@rot.T+x[i]+u))
    print('drive',len(frames),'frames, max xyz error',err)


def restart_cells(exe):
    # Abaqus/Explicit double=both, step FOLLOW, increment 0. Check each
    # quantity separately, so the large mass factor cannot hide a small U.
    refs = {
        'brick': [-6.94091577315703e-5,-0.06868503987789154,-196.64901733398438,
                  1.9301705360412598,-18.68777084350586],
        'tet': [-5.238337621449318e-7,-0.0005211001262068748,-0.002570750890299678,
                4553.02392578125,-0.14103220403194427],
    }
    for name,ref in refs.items():
        frames = solve(exe,name,p46i.restart_cell(name=='tet'))
        assert len(frames)==42
        old,new = frames[1,20],frames[2,0]
        for key in ('TimeValue','U','V','S','NT11'):
            near(old[key],new[key])
        assert new['EMSF']!=old['EMSF'] and new['StepTime']==[0.]
        vals = [new[key][1][0] for key in ('U','V','A')]+[new['EMSF'][0],new['S'][0][0]]
        np.testing.assert_allclose(vals,ref,rtol=1.e-6,atol=0.)
    print('restart acceleration and state OK, brick and tetrahedron')


def controls(exe):
    src = p46i.strain()
    assert not solve(exe,'off',src,'-novtk')
    for op in ['ADD','REPLACE','NEW']:
        text = src.rsplit('*End Step',1)[0] + (
            f'*Output,field,op={op},number interval=10\n*Node Output\nV\n*End Step\n')
        f = solve(exe,op,text)
        assert len(f)==22 and 'V' in f[2,0] and 'V' not in f[1,10]
        assert ('PEEQ' in f[2,10])==(op=='ADD')
    text = src.rsplit('*End Step',1)[0] + (
        '*Output,field,op=REPLACE,number interval=5\n*Node Output\nV\n*End Step\n')
    f = solve(exe,'mixed',text)
    assert 'S' in f[2,1] and 'V' not in f[2,1] and 'V' in f[2,2]
    f = solve(exe,'silence',src.rsplit('*End Step',1)[0]+'*Output,field,number interval=0\n*End Step\n')
    assert len(f)==11
    # 同一输出请求在两步中按各自时长分段，并沿用原集合与有效标志。
    pick = src.replace('*Step,name=LOAD','*Nset,nset=PICK\n2,3\n*Step,name=LOAD')
    pick = pick.replace('*Node Output','*Node Output,nset=PICK')
    pick = pick.replace('0.0001,0.001\n*Bulk','0.0001,0.002\n*Bulk',1)
    f = solve(exe,'selected',pick)
    assert len(f)==22 and f[1,10]['Increment']==[20] and f[2,10]['Increment']==[10]
    for (s,j),frame in f.items():
        mask = [int(n in (2,3)) for n in frame['ExternalNodeId']]
        assert frame['U_VALID']==frame['NT11_VALID']==mask
        near(frame['StepTime'],[j*(.0002 if s==1 else .0001)])
    # Inherited step-time amplitude holds. Total-time amplitude continues. NEW releases all old BCs.
    ramp = p46i.strain(ramp=True)
    hold = ramp[:ramp.rindex('*Boundary')]+'*End Step\n'
    for tag,txt,u in [('hold',hold,.001),('total',hold.replace('name=SHIFT','name=SHIFT,time=TOTAL TIME'),.002),
                      ('reset',hold.rsplit('*End Step',1)[0]+'*Boundary,op=NEW\nALL,1,3\n*End Step\n',.001)]:
        f = solve(exe,tag,txt)
        near(f[2,10]['U'][1],[u,0.,0.])
        near(f[2,0]['U'],f[1,10]['U'])
    print('output inheritance, replacement, suppression, amplitudes and reset passed')


def compare_split(f,ref):
    for (s,j),a in sorted(f.items()):
        b = ref[1,j+(s-1)*10]
        for key in ('xyz','U','UR','NT11','HFL','RFL','TEMP','S','PEEQ','CPRESS',
                    'CFRICWORK','CFRICHEAT','CSHEAR','RF','RM'):
            if key not in b:
                continue
            # A viscous traction at a restarted boundary uses the right-hand velocity.
            if (s,j)==(2,0) and key in ('CSHEAR','RF','RM'):
                continue
            near(a[key],b[key])


def sample(name,f):
    out = {}
    for key in ('NT11','RFL','HFL','TEMP','S','PEEQ','EMSF','CPRESS','CSHEAR'):
        if key not in f:
            continue
        val = np.asarray(f[key])
        if key+'_VALID' in f:
            val = val[np.asarray(f[key+'_VALID'])==1]
        if name=='FSW_I' and key in ('CPRESS','CSHEAR'):
            # Abaqus 在每个接触对的两侧分别取值。检查节点合成场，但按分对数据取极值。
            pairs = [f'{key}_PAIR_{i}' for i in range(1,5)]
            near(sum(f[k] for k in pairs),f[key])
            val = np.concatenate([f[k][f['CSTRESS_VALID_PAIR_'+k[-1]]==1] for k in pairs])
            assert val.size
        if key=='CSHEAR':
            val = np.linalg.norm(val,axis=1)
        if key=='CPRESS':
            out['Pmin'] = min(0.,float(val.min()))
            out['Pmax'] = max(0.,float(val.max()))
        out[key] = float(np.max(abs(val)))
    if name in ('I02','I03'):
        i = f['ExternalNodeId'].index(1)
        j = f['ExternalNodeId'].index(2)
        out.update(U1=f['U'][j][0],R1=f['RFL'][i],T1=f['NT11'][i],T2=f['NT11'][j])
        for key,ix in [('S',[0,4,8,1,2,5]),('HFL',[0,1,2])]:
            for k,c in enumerate(ix):
                out[key+'_'+str(k)] = f[key][0][c]
    else:
        full = name=='FSW_I'
        rp = np.flatnonzero(f['RigidReference'])
        assert len(rp)==1 and f['ExternalNodeId'][rp[0]]==(12423 if full else 90)
        for key in ('U','VR','RF','RM'):
            v = f[key][rp[0]]
            out[key] = float(v[1 if full else 2])
            if full and key in ('U','RF'):
                out[key+'Z'] = float(v[2])
    return out


def read_large(path):
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.ReadAllTensorsOn()
    reader.ReadAllFieldsOn()
    reader.Update()
    grid = reader.GetOutput()
    assert not reader.GetErrorCode() and grid.GetNumberOfPoints()==74235 and grid.GetNumberOfCells()==113634
    data = {'xyz':vtk_to_numpy(grid.GetPoints().GetData())}
    for attrs,count in [(grid.GetFieldData(),1),(grid.GetPointData(),74235),(grid.GetCellData(),113634)]:
        for i in range(attrs.GetNumberOfArrays()):
            arr = attrs.GetArray(i)
            assert arr.GetNumberOfTuples()==count and arr.GetName() not in data
            data[arr.GetName()] = vtk_to_numpy(arr)
    assert all(np.all(np.isfinite(v)) for v in data.values())
    return data


def engineering(exe,src):
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        deck = root/'FSW_I.inp'
        deck.write_text(src)
        subprocess.run([exe,deck,'-vtk'],cwd=root,check=True,stdout=subprocess.DEVNULL)
        yield from inspect_full(root)


def inspect_full(root):
    assert len(list(root.glob('FSW_I*.vtk')))==7
    assert 'TimeValue' not in read_large(root/'FSW_I_initial.vtk')
    for s in (1,2):
        for j in range(3):
            f = read_large(root/f'FSW_I_step{s}_{j}.vtk')
            assert f['Frame'][0]==3*(s-1)+j
            assert f['Step'][0]==s and f['StepFrame'][0]==j
            assert f['S_VALID'].sum()==50000 and f['NT11_VALID'].sum()==74234
            near(f['TimeValue'],[(s-1)*.002+j*.001])
            if (s,j)==(1,2):
                saved = {k:f[k].copy() for k in ('xyz','U','UR','NT11','S','PEEQ','HFL','TEMP',
                                                 'RFL','CFRICWORK','CFRICHEAT','ExternalNodeId','ModelNodeId')}
            if (s,j)==(2,0):
                for key,x in saved.items():
                    near(f[key],x)
                del saved
            yield s,j,f


def rows(name,frames,refs):
    count = 0
    for s,j,f in frames:
        ref = refs[name,s,j]
        assert f['Increment'][0]==int(ref['inc'])
        assert math.isclose(f['StepTime'][0],float(ref['t']),abs_tol=1.e-14,rel_tol=1.e-6)
        got = sample(name,f)
        for key,x in ref.items():
            if x and key not in ('case','step','frame','inc','t'):
                assert math.isfinite(float(x)) and math.isfinite(got[key]),(name,s,j,key)
                yield dict(case=name,step=s,frame=j,inc=ref['inc'],time=float(f['TimeValue'][0]),
                           field=key,abaqus=float(x),dgfem=got[key])
        count += 1
    assert sum(1 for k in refs if k[0]==name)==count


def unload(f):
    for j in range(1,4):
        assert min(f[2,j]['CPRESS'])<0. and f[2,j]['RF'][-1][-1]>0.
    for j in range(4,11):
        near(f[2,j]['CPRESS'],np.zeros_like(f[2,j]['CPRESS']))
        near(f[2,j]['CSHEAR'],np.zeros_like(f[2,j]['CSHEAR']))


def options(text,predict=False,project=False,explicit_pair=False):
    if explicit_pair:
        return re.sub(r'(?im)^\*contact pair,','*Contact Pair,DGFEM FORMULATION=EXPLICIT PAIR,',text)
    suffix = ''
    if predict:
        suffix += 'DGFEM STEP START=PREDICT,'
    if project:
        suffix += 'DGFEM TRANSFER=PROJECTED,'
    return re.sub(r'(?im)^\*contact pair,','*Contact Pair,'+suffix,text)


def contact_controls(exe):
    base = p46i.rubbing()
    for opt,reason in [('DGFEM STEP START=BAD','CARRY or PREDICT'),
                       ('DGFEM TRANSFER=BAD','BALANCED or PROJECTED'),
                       ('DGFEM TRANSFER=PROJECTED,type=MORTAR','requires node-to-surface'),
                       ('DGFEM FORMULATION=UNKNOWN','requires EXPLICIT PAIR'),
                       ('DGFEM FORMULATION=EXPLICIT PAIR,DGFEM TRANSFER=BALANCED','without individual overrides'),
                       ('DGFEM FORMULATION=EXPLICIT PAIR,type=MORTAR','requires node-to-surface')]:
        try:
            solve(exe,'badmode',base.replace('*Contact Pair,','*Contact Pair,'+opt+','))
        except RuntimeError as exc:
            assert reason in str(exc),str(exc)
        else:
            raise AssertionError(opt)
    a = solve(exe,'default',base)
    b = solve(exe,'named',base.replace('*Contact Pair,',
              '*Contact Pair,DGFEM STEP START=CARRY,DGFEM TRANSFER=BALANCED,'))
    for k in a:
        for name in ('NT11','CFRICADJ','CFRICHEAT','CPRESS','CSHEAR','RM'):
            near(a[k][name],b[k][name])


def pair_probes(exe):
    # 独立的 Abaqus/Explicit double=both 试验，参考值来自 ODB，不并入 175 项。
    base = p46g.rubbing(False,'0.,.5').replace('RP,1,1,1.0','RP,1,1,0.0')
    for mode in ('',',transition=TOUCHING',',transition=NONE'):
        film = '*Sfilm'+mode+'\nTIP,F,10.,100000.\nWORK,F,10.,100000.\n'
        text = base.replace('*Output,field',film+'*Output,field')
        a = solve(exe,'pair_film',options(text,explicit_pair=True))[1,10]
        assert max(a['CPRESS'])>0.
        for n in (5,11):
            t = a['NT11'][a['ExternalNodeId'].index(n)]
            np.testing.assert_allclose(t,0.0005573976086452603,rtol=1.e-6,atol=0.)

    base = p46g.rubbing(False,'1.,.5').replace('history,frequency=10','history,frequency=1')
    # 切向速度转向。比较 ALLFD，避免只检验法向力或仅看两侧热量之和。
    turns = [(.1,0.04075613245368004),(1.,0.056397467851638794),(3.,0.12858946621418)]
    for speed,work in turns:
        amp = '*Amplitude,name=TURN\n0.,0.,4.9e-6,0.,5.0e-6,1.,1.e-5,1.\n'
        bc = f'*Boundary,type=VELOCITY,amplitude=TURN\nRP,2,2,{speed}\n*Boundary,type=VELOCITY'
        text = base.replace('*Step,',amp+'*Step,').replace('RP,2,2,0.',bc)
        text = text.replace('field,number interval=10','field,frequency=1')
        a = solve(exe,'pair_turn',options(text,explicit_pair=True))[1,100]
        np.testing.assert_allclose(a['CFRICWORK'][0],work,rtol=1.e-6,atol=0.)

    # 第 11 个增量内首次闭合，按三种初始间隙比较该增量结束时的耗散。
    gaps = [(.15,0.00040939956670627),(.5,0.00024721166118979454),(.8,0.00010107496927957982)]
    for part,work in gaps:
        text = base.replace('RP,1,1,1.0','RP,1,1,20.').replace('number interval=10','number interval=100')
        for n in range(11,19):
            row = next(r for r in text.splitlines() if r.startswith(f'{n},'))
            xy,z = row.rsplit(',',1)
            text = text.replace(row,xy+','+str(float(z)+(10.+part)*1.e-7))
        a = solve(exe,'pair_gap',options(text,explicit_pair=True))[1,11]
        np.testing.assert_allclose(a['CFRICWORK'][0],work,rtol=1.e-6,atol=0.)

    # 扭曲单元的中心温度与八节点均值相等，即使各节点分摊体积已不相同。
    text = p46i.strain(False).replace('7,1.,1.,1.','7,1.2,1.,1.')
    text = text.replace('1,11,11,20.','1,11,11,20.\n7,11,11,60.')
    frames = solve(exe,'brick_temp',text)
    for a in frames.values():
        close(a['TEMP'][0],sum(a['NT11'])/8.)
    print('Discrete pair convection, turns, first closure and distorted brick temperature passed')


def check(exe,fsw=None,predict=False,project=False,film_none=False,explicit_pair=False):
    with Path(__file__).with_name('p46i_reference.csv').open() as stream:
        records = list(csv.DictReader(stream))
    refs = {(r['case'],int(r['step']),int(r['frame'])):r for r in records}
    assert len(refs)==len(records)==697
    result = []
    for name,source in p46i.decks(fsw):
        text = options(source,predict,project,explicit_pair)
        if name=='FSW_I':
            if film_none:
                assert text.count('*Sfilm\n')==2
                text = text.replace('*Sfilm\n','*Sfilm,transition=NONE\n')
            result.extend(rows(name,engineering(exe,text),refs))
            continue
        f = solve(exe,name,text)
        if name in ('I13','I14'):
            unload(f)
            for i,mode in enumerate(methods):
                surface = options(source,predict or explicit_pair)
                unload(solve(exe,name+'surf'+str(i),choose(surface,mode)))
        for k in ('xyz','NT11','U','UR','RFL','S','PEEQ','HFL','TEMP','CFRICWORK','CFRICHEAT'):
            if k in f[1,10]:
                near(f[2,0][k],f[1,10][k])
        if name in ('I01','I02','I03','I04'):
            if name in ('I02','I03'):
                src = p46i.strain(False,name=='I03')
                assert min(f[2,0]['PEEQ'])>0.
            else:
                src = p46i.rubbing(False,1. if name=='I04' else 100.)
            # 分步与单步等价性专门检验无额外试量的 CARRY 模式。
            carry = options(source,False,project or explicit_pair)
            split = solve(exe,name+'carry',carry) if predict or explicit_pair else f
            compare_split(split,solve(exe,name+'whole',options(src,False,project or explicit_pair)))
        # Abaqus 输出时钟偶尔跨过整数增量。仅加密输出，用 ODB 实际增量号取样。
        dense = re.sub(r'number interval=\d+', 'frequency=1',text)
        g = solve(exe,name+'all',dense)
        matched = ((s,j,g[s,int(r['inc'])]) for (tag,s,j),r in refs.items() if tag==name)
        result.extend(rows(name,matched,refs))
    for i,mode in enumerate(methods):
        compare_split(solve(exe,'split'+str(i),choose(p46i.rubbing(),mode)),
                      solve(exe,'whole'+str(i),choose(p46i.rubbing(False),mode)))
    if fsw:
        assert len(result)==7408 and len({(r['case'],r['field']) for r in result})==175
    return result


def errors(result):
    groups = {}
    for r in result:
        k = (r['case'],r['field'])
        a,b = r['abaqus'],r['dgfem']
        peak,err = groups.get(k,(0.,0.))
        groups[k] = max(peak,abs(a)),max(err,abs(a-b))
    return {k:100.*d/p if p else float('inf') for k,(p,d) in groups.items() if d>max(1.e-10,p*1.e-6)}


def restart_balance(f,dt):
    # 不改变机械功和参考数据。零时间预测替换上一增量的待施加热量。
    heat = f['CFRICHEAT'][0]
    close(heat,f['CFRICWORK'][0])
    energy = [0.,0.]
    for n,t,q,valid in zip(f['ExternalNodeId'],f['NT11'],f['QFRIC'],f['NT11_VALID']):
        assert valid==int(n!=90) and q>=0.
        energy[int(n>8)] += capacity(n,True)*t + q*dt
    for total in energy:
        close(total,.5*(heat+f['CFRICADJ'][0]))


def audit(exe,result,predict=False,project=False,explicit_pair=False):
    # 独立检查节点内能和待施加热量，步初仍由上个已接受增量的时长换算功率。
    first = {(r['case'],r['field']):r for r in result if r['step']==2 and r['frame']==0}
    after = {(r['case'],r['field']):r for r in result if r['step']==2 and r['frame']==1}
    bound = 0.
    for name,text in p46i.decks():
        if name in ('I02','I03'):
            continue
        text = options(text,predict,project,explicit_pair)
        f = solve(exe,name+'heat',text.replace('NT,RFL','NT,RFL,QFRIC'))
        dt = 1.e-7
        adj = 0.
        for (s,j),frame in sorted(f.items()):
            if j:
                dt = frame['DT'][0]
            if predict:
                if (s,j)==(2,0):
                    adj = (sum(frame['QFRIC'])-sum(f[1,10]['QFRIC']))*dt
                restart_balance(frame,dt)
            else:
                balance(frame,dt,True)
            close(frame['CFRICADJ'][0],adj)
        if predict:
            continue
        # 以下两式只用于诊断圆盘试验，绝不改变参考解、求解器状态或验收差值。
        # 假定步首多预测一次弹性黏着位移，检验等效扭矩差是否与新角速度成正比。
        a = f[2,0]
        omega = a['VR'][-1][-1]
        if name in ('I04','I05','I06','I09','I10','I11'):
            kt = 16*(.06**2/4)*1.e12*.01**2
            r = first[name,'RM']
            near(r['abaqus'],r['dgfem']+kt*omega*1.e-7,1.e-6)
        # 确定滑动的圆盘使用步初饱和扭矩。停转或反向尚未滑移时预测耗散为零。
        if name in ('I01','I07','I08','I09','I12','I14'):
            trial = a['RM'][-1][-1]*max(0.,omega)*1.e-7
            carried = sum(a['QFRIC'])*1.e-7
            change = (trial-carried)*.5/(16*capacity(13,True))
            r = after[name,'NT11']
            bound = max(bound,abs(r['abaqus']-r['dgfem']-change))
    if predict:
        print('restart prediction and energy balance OK')
    else:
        print('energy balance OK, first temperature difference diagnostic residual (K)',bound)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('exe',type=Path)
    parser.add_argument('--fsw',type=Path)
    parser.add_argument('--csv',type=Path)
    parser.add_argument('--predict',action='store_true',help='predict restart slip on frictional pairs')
    parser.add_argument('--project',action='store_true',help='project reaction forces on main nodes')
    parser.add_argument('--explicit-pair',action='store_true',help='coupled explicit discrete pairs, original SFILM')
    parser.add_argument('--film-none',action='store_true',help='FSW_I sensitivity run with TRANSITION=NONE')
    parser.add_argument('--strict',action='store_true')
    args = parser.parse_args()
    if args.explicit_pair and (args.predict or args.project or args.film_none):
        parser.error('--explicit-pair must be used without individual overrides or film changes')
    exe = args.exe.resolve()
    motion(exe)
    restart_cells(exe)
    controls(exe)
    contact_controls(exe)
    if args.explicit_pair:
        pair_probes(exe)
    result = check(exe,args.fsw,args.predict,args.project,args.film_none,args.explicit_pair)
    audit(exe,result,args.predict or args.explicit_pair,args.project,args.explicit_pair)
    if args.csv:
        with args.csv.open('w',newline='',encoding='ascii') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(result[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(result)
    failed = errors(result)
    print(len(result),'comparisons, above tolerance (%)',failed)
    if failed and args.strict:
        raise SystemExit(1)
