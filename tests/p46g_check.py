"""P46 G. Run with Python + VTK and DGFEM.exe, optionally the original FSW.inp."""
import csv
import math
from pathlib import Path
import re
import sys
from p46e_vtk import solve
from p46f import deck, isothermal
from p46g import cases, cooling, rubbing


def close(actual, expected, tol=2.e-11):
    assert math.isclose(actual, expected, rel_tol=2.e-10, abs_tol=tol), (actual, expected)


def run(exe, name, text):
    return solve(exe, name, text.replace('NT,RFL','NT,RFL,QFRIC,QFILM'))


def capacity(node, disk):
    # Independent nodal capacities, in J/K. No thermal DOF on reference point 90.
    if node==90:
        return 0.
    if node<=8:
        vol = .06**2*.01/8
    elif not disk:
        vol = .02**2*.01/8
    else:
        vol = 8*.01**3*math.sin(math.pi/8)/3/(4 if node<=12 else 32)
    return 7800.*460.*vol


def balance(frame, dt, disk=False, eta=1., share=.5):
    # Current trial energy becomes an explicit source at the next increment.
    heat = frame['CFRICHEAT'][0]
    close(heat, eta*frame['CFRICWORK'][0])
    energy = [0.,0.]
    for n,valid,temp,q in zip(frame['ExternalNodeId'], frame['NT11_VALID'],frame['NT11'],frame['QFRIC']):
        assert valid==int(n!=90) and q>=0.
        energy[int(n>8)] += capacity(n,disk)*temp + q*dt
    close(energy[0],(1.-share)*heat)
    close(energy[1],share*heat)


def reference(exe):
    report = {}
    with Path(__file__).with_name('p46g_reference.csv').open() as fh:
        rows = list(csv.DictReader(fh))
    valid = 0
    for name,src in cases().items():
        f = run(exe,name,src.replace('number interval=10','number interval=100'))
        assert len(f)==101
        tet, disk = name=='G_tet', name=='G_spin'
        film = tet or name=='G_cube'
        dt = 1.e-5 if film else 1.e-7
        for j in range(101):
            a = f[1,j]
            close(a['StepTime'][0], j*dt)
            assert a['Increment']==[j]
            if film:
                area = (math.sqrt(3) if tet else 6.)*.01**2
                cap = 1./(6*math.sqrt(2)) if tet else 1.
                temp = 20.+80.*(1.-dt*1.e5*area/cap)**j
                for t in a['NT11']:
                    close(t,temp)
                close(sum(a['QFILM']),1.e5*area*(20.-temp))
                assert not any(a['QFRIC_VALID'])
                if j:
                    last = f[1,j-1]
                    close(cap*(temp-last['NT11'][0]),dt*sum(last['QFILM']))
            else:
                eta, share = (.8,.25) if name=='G_split' else (1.,.5)
                balance(a,dt,disk,eta,share)
                prev = f[1,max(0,j-1)]['CFRICHEAT'][0]
                close(a['CFRICHEAT'][0]-prev,dt*sum(a['QFRIC']))
                assert not any(a['QFILM_VALID'])
        err,peak,loss,ref = 0.,0.,0.,0.
        samples = [r for r in rows if r['case']==name]
        assert len(samples)==11*len(a['NT11'])
        for r in samples:
            frame = f[1,int(r['inc'])]
            close(frame['StepTime'][0],float(r['time']),1.e-10)
            node = int(r['node'])
            i = frame['ExternalNodeId'].index(node)
            if node==90:
                assert frame['NT11_VALID'][i]==0
                continue
            valid += 1
            t = float(r['NT11'])
            err = max(err,abs(frame['NT11'][i]-t))
            peak = max(peak,abs(t))
            if not film:
                inc = round(float(r['work_time'])/dt)
                h = f[1,inc]
                close(h['StepTime'][0],float(r['work_time']),1.e-12)
                loss = max(loss,abs(h['CFRICWORK'][0]-float(r['ALLFD'])))
                ref = max(ref,abs(float(r['ALLFD'])))
        print(name,'max NT11 abs, normalized %, ALLFD %, final Tmax',err,100.*err/peak,
              100.*loss/ref if ref else '-',max(a['NT11']))
        assert err/peak<1.e-6 and (film or loss/ref<1.e-6)
        # Only small scalar histories survive cleanup of the VTK frames.
        metrics = []
        for j in range(101):
            frame = f[1,j]
            if film:
                metrics.append([max(frame['NT11']),-sum(frame['QFILM'])])
            else:
                energy = [0.,0.]
                for n,t in zip(frame['ExternalNodeId'],frame['NT11']):
                    energy[int(n>8)] += capacity(n,disk)*t
                metrics.append([max(frame['NT11']),frame['CFRICWORK'][0],*energy,dt*sum(frame['QFRIC'])])
        odb = {}
        for row in samples:
            inc = int(row['inc'])
            if row['node']!='90':
                odb[inc] = max(odb.get(inc,0.),float(row['NT11']))
        report[name] = dict(data=metrics,odb=sorted(odb.items()),err=err,pct=100.*err/peak)
    assert valid==770
    return report


def contact(exe):
    # The first surface always receives 25%, even if the integration side changes.
    for method in ('NODE TO SURFACE','SURFACE TO SURFACE','MORTAR'):
        for wt in (0.,.5,1.):
            src = rubbing(False,'.8,.25',wt)
            if wt==1. and method=='NODE TO SURFACE':
                # Reverse only the order of this nonmatching pair to get valid node projections.
                src = src.replace('TIP,WORK','WORK,TIP').replace('.8,.25','.8,.75')
            src = src.replace('*Contact Pair,','*Contact Pair,type='+method+',')
            a = run(exe,'pair',src)[1,10]
            assert a['CFRICWORK'][0]>0.
            balance(a,1.e-7,eta=.8,share=.25)
        # Growing temperature must feed back into mu, while zero conversion is isothermal.
        text = deck(True, moves=[(0.,-1.),(1.,0.)]).replace('RF,NT','RF,NT,RFL')
        text = text.replace('*Contact Pair,','*Contact Pair,type='+method+',')
        hot = run(exe,'hot',text)[2,10]
        cold = run(exe,'cold',isothermal(text))[2,10]
        assert max(hot['NT11'])>max(cold['NT11']) and cold['CFRICHEAT']==[0.]
        tip = hot['ExternalNodeId'].index(90)
        assert 0.<abs(hot['RM'][tip][2])<abs(cold['RM'][tip][2])
    for gap,share in [('',.5),('1.,',.5),(',.25',.25),('1.,0.',0.),('1.,1.',1.)]:
        a = run(exe,'share',rubbing(False,gap))[1,10]
        balance(a,1.e-7,share=share)
    # Carry the last accepted heat through step zero and a change of time increment.
    text = rubbing(True,moves=[(1.,-1.),(1.,0.)])
    pos = text.rindex('1e-07,1e-05')
    text = text[:pos]+text[pos:].replace('1e-07,1e-05','5e-08,1e-05')
    f = run(exe,'carry',text)
    for key in ('NT11','QFRIC','CFRICHEAT','TimeValue'):
        assert f[1,10][key]==f[2,0][key]
    for (step,j),frame in f.items():
        balance(frame,5.e-8 if step==2 and j else 1.e-7,True)
    # Constraining all temperatures must extract all newly generated heat.
    src = rubbing(False).replace('BASE,1,3','BASE,1,3\nBASE,11,11,0.\nBODY,11,11,0.')
    a = run(exe,'sink',src)[1,10]
    assert max(a['NT11'])==0. and sum(a['QFRIC'])>0.
    close(sum(a['RFL']),-sum(a['QFRIC']))
    print('Contact energy, partition, feedback, carry and thermal reaction passed')


def film(exe):
    src = cooling(steps=4)
    src = src.replace('*Step,name=COOL1','*Amplitude,name=ENV\n0.,1.,.001,2.\n'
                      '*Amplitude,name=COEF\n0.,.5,.001,1.\n*Step,name=COOL1')
    src = src.replace('*Sfilm','*Sfilm,sink amplitude=ENV,film amplitude=COEF')
    for step,row in [(3,'*Sfilm,op=MOD\nAIR,F,120.,1000.'),(4,'*Sfilm,op=NEW')]:
        pos = src.index('*Output',src.index(f'*Step,name=COOL{step}'))
        src = src[:pos]+row+'\n'+src[pos:]
    f = run(exe,'multi',src)
    assert len(f)==44
    for (step,j),a in f.items():
        close(a['TimeValue'][0],.001*(step-1+j/10))
        if j==0 and step>1:
            assert f[step-1,10]['NT11']==a['NT11']
        s = j/10 if step==1 else 1.
        sink = 20.*(1.+s) if step<3 else 120.
        h = 5.e4*(1.+s) if step<3 else (1000. if step==3 else 0.)
        close(sum(a['QFILM']),.0006*h*(sink-a['NT11'][0]))
    assert not any(f[4,10]['QFILM_VALID'])
    assert f[3,10]['NT11'][0]>f[3,0]['NT11'][0]
    src = cooling().replace('ALLN,1,3','ALLN,1,3\nALLN,11,11,100.')
    a = run(exe,'fixed',src)[1,10]
    close(sum(a['RFL']),4800.)
    close(sum(a['QFILM']),-4800.)
    # An opposite face shares the same element. Contact must only mask TIP.
    src = rubbing(False,'0.,.5').replace('*Rigid Body','*Surface,name=TOP,type=ELEMENT\nTOOL,S2\n*Rigid Body')
    src = src.replace('*Output,field','*Sfilm\nTIP,F,10.,100.\nTOP,F,10.,100.\n*Output,field')
    for method in ('NODE TO SURFACE','SURFACE TO SURFACE','MORTAR'):
        text = src.replace('*Contact Pair,','*Contact Pair,type='+method+',')
        for cover in (True,False):
            a = run(exe,'covered',text if cover else text.replace('*Sfilm','*Sfilm,transition=NONE'))[1,10]
            for i,n in enumerate(a['ExternalNodeId']):
                assert a['QFILM_VALID'][i]==int(11<=n<=18)
                val = 0. if n<11 or n>18 or (cover and n<=14) else .01*(10.-a['NT11'][i])
                close(a['QFILM'][i],val)
    src = rubbing(False).replace('NT,RFL','NT,RFL\n*Node Output,nset=BODY\nQFRIC')
    a = solve(exe,'mask',src)[1,10]
    assert a['QFRIC_VALID']==[int(11<=n<=14) for n in a['ExternalNodeId']]
    assert not solve(exe,'off',src,'-novtk')
    print('Film amplitudes, inheritance, replace, remove, touching, output masks and -novtk passed')


def reject(exe):
    for src, msg in [
            (cooling().replace('20.,100000.','20.,-1.'),'negative SFILM'),
            (cooling().replace('20.,100000.','20.,1.e10'),'stability limit'),
            (cooling().replace('*Sfilm','*Sfilm,transition=BAD'),'TRANSITION'),
            (cooling().replace('*Sfilm','*Sfilm,sink amplitude=BAD'),'amplitude'),
            (cooling().replace('AIR,F,','AIR,FNU,'),'expected surface'),
            (cooling().replace('*Sfilm','*Sfilm,op=NEW\n*Sfilm'),'consistent SFILM'),
            (rubbing(False,'1.,1.1'),'partition'),
            (rubbing(False,'-.1,.5'),'partition'),
            (rubbing(False,'1.,.5,1.'),'secondary share'),
            (cooling().replace('*Material','*Gap Heat Generation\n1.,.5\n*Material'),'under SURFACE'),
            (rubbing(False,'1.,.5\n*Gap Heat Generation\n1.,.5'),'duplicate')]:
        try:
            solve(exe,'bad',src)
        except RuntimeError as exc:
            assert msg in str(exc),str(exc)
        else:
            raise AssertionError(msg)
    print('Invalid inputs and thermal stability bounds passed')


def engineering(exe,path):
    # Short unscaled copy. Preserve every G condition, contact pair and original mesh.
    src = path.read_text(encoding='latin1').split('*End Step')[0]+'*End Step\n'
    src = '\n'.join(x for x in src.splitlines() if not x.startswith('**'))+'\n'
    src = re.sub(r'(?im)^\*Variable Mass Scaling.*\n[^\n]*\n','',src)
    src = src.replace('0.0001, 1.\n','1e-8,2e-7\n').replace('number interval=200','number interval=2')
    src = src.replace('A, NT, RF, RFL, U, V','A, NT, RF, RFL, U, V, QFRIC, QFILM')
    assert [src.count(x) for x in ('*Contact Pair','*Gap Heat Generation','*Sfilm','1e-8,2e-7')]==[4,2,2,1]
    f = solve(exe,'g_fsw',src)
    start, mid, end = f[1,0],f[1,1],f[1,2]
    assert len(f)==3 and end['Increment']==[20] and len(end['xyz'])==74235
    assert start['CFRICWORK']==[0.] and sum(start['QFRIC'])==0.
    assert end['CFRICWORK'][0]>mid['CFRICWORK'][0]>0.
    assert end['CFRICWORK']==end['CFRICHEAT']
    assert sum(end['QFRIC'])>0. and sum(end['QFILM'])>0. and max(end['NT11'])>20.
    print('FSW 20 increments: J, W friction, W film, Tmax',end['CFRICHEAT'][0],
          sum(end['QFRIC']),sum(end['QFILM']),max(end['NT11']))


if __name__=='__main__':
    exe = Path(sys.argv[1]).resolve()
    report = reference(exe)
    contact(exe)
    film(exe)
    reject(exe)
    if len(sys.argv)>2 and sys.argv[2]!='--report':
        engineering(exe, Path(sys.argv[2]))
    if '--report' in sys.argv:
        import json
        page = Path(__file__).with_name('P46G.htm')
        data = json.dumps(report,allow_nan=False,separators=(',',':'))
        html,count = re.subn(r'(?m)^const jobs = .*;$','const jobs = '+data+';',page.read_text(encoding='utf8'))
        assert count==1
        page.write_text(html,encoding='utf8')
