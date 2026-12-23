"""P46 F. Read production VTK in temporary directories. Requires Python with VTK."""
import csv
import math
from pathlib import Path
import sys
from p46e_vtk import solve
from p46f import box, cases, crossing, deck, isothermal, radius, sides

exe = Path(sys.argv[1]).resolve()


def close(a,b,atol=1.e-7,rtol=2.e-8):
    assert math.isclose(a,b,abs_tol=atol,rel_tol=rtol), (a,b)


def measure(f):
    ids = f['ExternalNodeId']
    rp = ids.index(90)
    tip = [i for i,n in enumerate(ids) if 10<n<90]
    fn = f['CNORMF']
    ft = f['CSHEARF']
    # Check global action-reaction and moment equilibrium about the origin.
    for k in range(3):
        i,j = (k+1)%3,(k+2)%3
        close(sum(v[k] for v in fn),0.,1.e-6)
        close(sum(v[k] for v in ft),0.,1.e-6)
        close(sum(x[i]*(q[j]+s[j])-x[j]*(q[i]+s[i])
                  for x,q,s in zip(f['xyz'],fn,ft)),0.,1.e-7)
    close(sum(fn[i][2] for i in tip),-f['RF'][rp][2])
    return [-f['RF'][rp][2],f['RF'][rp][0],f['RM'][rp][2],
            max(f['CPRESS'][i] for i in tip),sum(math.hypot(*ft[i]) for i in tip),
            f['CFRICWORK'][0]]


def reference():
    with Path(__file__).with_name('p46f_reference.csv').open() as fh:
        rows = list(csv.DictReader(fh))
    print('Peak-normalized maxima (%) over all samples, followed by end errors (%)')
    print('case            Fn         Fx         Mz      CPRESS         Ft      ALLFD')
    for name,text in cases():
        # Only change output frequency. ODB field frame 3 can be increment 31,
        # whereas history sample 3 is increment 30. Compare actual increments.
        frames = solve(exe,name,text.replace('number interval=10','number interval=100'))
        assert len(frames)==101*text.count('*Step,')
        samples = [row for row in rows if row['case']==name]
        assert len(samples)==len(frames)//101*11
        peak,err = [0.]*6,[0.]*6
        prev = 0.
        for key in sorted(frames):
            loss = frames[key]['CFRICWORK'][0]
            assert loss>=prev and frames[key]['Increment']==[key[1]]
            prev = loss
        for row in samples:
            step = int(row['step'])
            field = frames[step,int(row['field_inc'])]
            hist = frames[step,int(row['history_inc'])]
            close(field['StepTime'][0],float(row['field_time']),1.e-11)
            close(hist['StepTime'][0],float(row['history_time']),1.e-11)
            real = measure(field)
            real[-1] = hist['CFRICWORK'][0]
            diff = []
            for i,key in enumerate(('Fn','Fx','Mz','CPRESSmax','Ft','ALLFD')):
                ref = float(row[key])
                peak[i] = max(peak[i],abs(ref))
                diff.append(abs(real[i]-ref))
                err[i] = max(err[i],diff[i])
        for label,values in [(name,err),('  end',diff)]:
            print(f'{label:12}',*(f'{100*v/p:10.4g}' if p>1.e-8 else '        --'
                                  for v,p in zip(values,peak)))
        axis = 2 if 'spin' in name or name.startswith('run1') else 1
        # Regression bounds for these decks only. Always display two-step transition discrepancies.
        for i in [0,axis,3,4]:
            assert diff[i]/peak[i]<5.e-5, (name,i)
        if name.startswith('run'):
            for i in [0,axis,3,4,5]:
                assert err[i]/peak[i]<5.e-5, (name,i)
        else:
            assert diff[5]/peak[5]<.025, name


def checks():
    quiet = '*Contact Damping,definition=CRITICAL DAMPING FRACTION\n0.,\n*Initial Conditions'
    moves = [(0,-1),(.1,0),(.1,0),(1,0),(-1,0),(0,1.5),(0,-.75)]
    text = deck(moves=moves,intervals=2).replace('*Initial Conditions',quiet)
    f = solve(exe,'reverse',isothermal(text))
    for k,force in enumerate([0.,3600.,7200.,10800.,-10800.,0.,0.],1):
        close(measure(f[k,2])[1],force)
        if k>1:
            close(measure(f[k,0])[1],measure(f[k-1,2])[1])
            close(measure(f[k,0])[-1],measure(f[k-1,2])[-1])
    close(measure(f[5,1])[1],-7200.)
    close(measure(f[3,2])[-1],0.)
    close(measure(f[4,2])[-1],10800.*9.e-6)
    assert measure(f[4,2])[-1]<measure(f[5,2])[-1]
    close(measure(f[6,2])[0],0.)
    close(measure(f[7,2])[0],9000.)
    for a,b,coef in [(0,20,.30),(100,200,.27),(1400,1800,.04)]:
        for disk in (False,True):
            f = solve(exe,'temp',isothermal(deck(disk,temps=(a,b),intervals=2)))
            fn,fx,mz,pressure,ft,loss = measure(f[2,2])
            # Each rigid probe uses the deformable projection area. Center carries no torque.
            count = sides+1 if disk else 4
            close(fn,count*9000.)
            close(ft,(count-int(disk))*9000.*coef,rtol=1.e-6)
            close(mz,ft*radius if disk else 0.,rtol=1.e-6)
            assert loss>0. and pressure>0.
    for weight,rev,result in [(None,False,18000.),(.25,False,27000.),(1.,True,36000.)]:
        f = solve(exe,'weight',deck(weight=weight,reverse=rev,intervals=2))
        close(measure(f[2,2])[0],result)
    # Both directions participate over matching faces.
    f = solve(exe,'equal',deck(weight=None,width=radius,moves=[(0,-1),(0,0)],law=None))
    close(measure(f[2,10])[0],4000.)
    close(measure(f[2,10])[-1],0.)
    for bad,token in [('weight=1.5','WEIGHT'),('weight=0,adjust=0.1','ADJUST'),('0.30,,,250.','increasing temperatures'),
                      ('0.30,1.,,25.','expected *FRICTION'),('-1000.,','pressure slope'),
                      ('shear traction slope=-1','SHEAR TRACTION SLOPE')]:
        old = 'weight=0' if bad.startswith('weight') else '0.30,,,25.'
        if bad.startswith('-'): old='1000000000000.0,'
        if bad.startswith('shear'): old='shear traction slope=1000000000000.0'
        assert old in text
        try:
            solve(exe,'bad',text.replace(old,bad))
        except RuntimeError as exc:
            assert token in str(exc), str(exc)
        else:
            raise AssertionError(bad)
    print('Stick, reversal, detachment, recontact, thermal table, weights and invalid inputs passed')


def transfer():
    frames = solve(exe,'cross',crossing())
    for j in range(11):
        f = frames[2,j]
        i = f['ExternalNodeId'].index(12)
        close(f['xyz'][i][0],(j-5)*2.e-7,1.e-13)
        close(f['CSHEARF'][i][0],-45.*j)
        close(f['CFRICWORK'][0],0.)
    # The secondary is still at 25. The projected temperature rises to 575.
    # The interface therefore uses the table value mu(300)=0.24.
    text = deck(intervals=2)
    index = text.rindex('*Output,field')
    text = text[:index]+'*Boundary\nBASE,11,11,575.\n'+text[index:]
    f = solve(exe,'hot',isothermal(text))[2,2]
    close(measure(f)[1],.24*36000.)
    print('Facet crossing and in-step contact temperature passed')


def common_spin():
    # Co-rotating bodies, nonzero penetration. A rotating normal alone is not a slip.
    text=deck(moves=[(0,-1),(0,0)],intervals=2)
    text=text.replace('*Node,nset=RP','*Node,nset=SUPPORT\n91,0.,0.,0.\n*Node,nset=RP').replace('*Material,','*Rigid Body,ref node=SUPPORT,elset=PLATE\n*Material,').replace('BASE,1,3','SUPPORT,1,5')
    text=text.replace('RP,6,6,0.0','RP,6,6,0.0\nSUPPORT,6,6,0.',1).replace('RP,6,6,0.0\n*Output','RP,6,6,10000.\nSUPPORT,6,6,10000.\n*Output')
    frames=solve(exe,'common',text)
    assert abs(frames[2,2]['U'][8][0])>.001
    for f in frames.values():
        assert max(math.hypot(*v) for v in f['CSHEARF'])<1.e-7
        assert f['CFRICWORK']==[0.]


def regions():
    # Two different tools on one plate. Split field selection by CPSET.
    text=isothermal(deck(intervals=2))
    extra=['*Node,nset=SECOND']
    for i,(x,y,z) in enumerate(box(.005,0.),21):
        extra.append(f'{i},{x+.02},{y},{z}')
    extra+=['*Node,nset=RP2','91,.02,0.,0.', '*Element,type=C3D8RT,elset=BLOCK','3,21,22,23,24,25,26,27,28',
            '*Solid Section,elset=BLOCK,material=METAL',',','*Surface,type=ELEMENT,name=FACE2','BLOCK,S1',
            '*Rigid Body,ref node=RP2,elset=BLOCK']
    text=text.replace('*Material,','\n'.join(extra)+'\n*Material,')
    text=text.replace('*Initial Conditions','*Surface Interaction,name=DRY\n*Surface Behavior,pressure-overclosure=LINEAR\n1.e9,\n*Initial Conditions')
    text=text.replace('BASE,25.0','SECOND,25.\nBASE,25.0').replace('TIP,WORK','TIP,WORK\n*Contact Pair,interaction=DRY,mechanical constraint=PENALTY,cpset=OTHER,weight=0\nFACE2,WORK')
    text=text.replace('RP,3,3,-1.0','RP,3,3,-1.0\nRP2,1,2,0.\nRP2,3,3,-1.0\nRP2,4,6,0.').replace('RP,3,3,0.0','RP,3,3,0.0\nRP2,3,3,0.')
    text=text.replace('CSTRESS,CFORCE','CSTRESS\n*Contact Output,cpset=OTHER\nCFORCE')
    frames=solve(exe,'two',text)
    assert frames[1,0]['CFRICWORK']==[0.]
    for (step,index),f in frames.items():
        ids=f['ExternalNodeId']
        assert f['CFORCE_VALID']==[int(5<=n<=8 or 21<=n<=24) for n in ids]
        assert f['CSTRESS_VALID']==[int(5<=n<=8 or 11<=n<=14) for n in ids]
        close(f['TimeValue'][0],1.e-5*(step-1+index/2),1.e-13)
    f=frames[2,2]
    close(f['CPRESS'][ids.index(11)],9.e7)
    close(f['CPRESS'][ids.index(21)],0.)
    close(f['CNORMF'][ids.index(21)][2],9.)
    close(f['CNORMF'][ids.index(11)][2],0.)
    close(f['CFRICWORK'][0],.0756)
    assert not solve(exe,'off',text,'-novtk')
    print('Co-rotation, independent contact outputs, time, masks and -novtk passed')


def smoke(path):
    # Keep the input, assembly, material, motion and all four contact pairs intact.
    # Omit G/H-only keywords from a temporary short copy. No source file is changed.
    import re
    text=path.read_text(encoding='latin1').split('*End Step')[0]+'*End Step\n'
    text='\n'.join(line for line in text.splitlines() if not line.startswith('**'))+'\n'
    text=re.sub(r'(?im)^\*(Gap Heat Generation|Sfilm|Variable Mass Scaling).*\n[^\n]*\n','',text)
    text=text.replace('0.0001, 1.\n','1e-8,2e-7\n').replace('number interval=200','number interval=2')
    assert (text.count('*Contact Pair'),text.count('*Friction'),text.count('1e-8,2e-7'))==(4,2,1)
    f=solve(exe,'fsw_start',text)
    assert len(f)==3 and max(f[1,0]['CPRESS'])==0.
    end=f[1,2]
    assert end['Increment']==[20] and end['CFRICWORK'][0]>f[1,1]['CFRICWORK'][0]>0.
    press=max(end['CPRESS'])
    shear=max(math.hypot(*v) for v in end['CSHEAR'])
    assert press>0. and shear>0. and len(end['xyz'])==74235
    print('FSW 20 increments, pressure, shear, work',press,shear,end['CFRICWORK'][0])


if __name__ == '__main__':
    checks()
    transfer()
    common_spin()
    regions()
    reference()
    if len(sys.argv)>2:
        smoke(Path(sys.argv[2]))
