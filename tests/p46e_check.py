"""Run with Python + numpy. Compare actual DGFEM solves at the ODB frame times."""
import json
import csv
import math
from pathlib import Path
import subprocess
import shlex
import sys
import tempfile
import numpy as np
from p46e import cases, deck, cube, omega, off

def run(exe, folder, source, reject=None):
    path=folder/'check.inp'
    path.write_text(source)
    proc=subprocess.run([exe,str(path)],cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    out=proc.stdout.decode(errors='replace')
    if reject:
        if not proc.returncode or reject not in out:
            raise RuntimeError(out)
        return
    if proc.returncode:
        raise RuntimeError(out)
    nodes, bodies={}, {}
    for line in out.splitlines():
        if line.startswith(('BODY ','NODE ')):
            typ,num,*vals=shlex.split(line)
            num=num.upper()
            data=np.array(vals,float)
            if not np.isfinite(data).all():
                raise ValueError(line)
            dest=nodes if typ=='NODE' else bodies
            if num in dest:
                raise ValueError('duplicate qualified node label')
            dest[num]=data
    if not bodies or not nodes:
        raise RuntimeError(out)
    return nodes,bodies

def rotation(v):
    x,y,z=v
    theta=np.linalg.norm(v)
    if theta==0:
        return np.eye(3)
    W=np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])/theta
    return np.eye(3)+np.sin(theta)*W+2*np.sin(.5*theta)**2*(W@W)

def frames(src,odb):
    # Only the stop time changes. Every requested frame falls on a full increment.
    parts=src.split('*Step,')
    if len(odb)!=6*(len(parts)-1):
        raise ValueError('missing ODB frames')
    for i,step in enumerate(parts[1:]):
        lines=step.splitlines()
        args=lines[2].split(',')
        duration=float(args[1])
        for j in range(1,6):
            key,time,field=odb[6*i+j]
            end=duration*j/5
            if not math.isclose(time,end,rel_tol=1.e-7) or 'name='+key not in lines[0]:
                raise ValueError((time,end,key))
            args[1]=str(end)
            lines[2]=','.join(args)
            yield key,end,'*Step,'.join(parts[:i+1]+['\n'.join(lines)])+'\n',field

def compare(nodes,bodies,field):
    if set(nodes)!=set(field['U']):
        raise ValueError('node set changed')
    for key,nd in nodes.items():
        actual={'U':nd[16:19],'V':nd[3:6],'A':nd[9:12]}
        if key in bodies:
            body=bodies[key]
            actual.update(UR=nd[19:22],VR=nd[6:9],AR=nd[12:15],RF=body[13:16],RM=body[16:19])
        else:
            actual['NT11']=nd[15:16]
        for var,a in actual.items():
            b=np.array(field[var][key])
            if var=='UR':
                a,b=rotation(a),rotation(b)
            err=np.linalg.norm(a-b)
            norm=np.linalg.norm(b)
            if not np.isfinite(err):
                raise ValueError(var)
            yield var,key,float(err),float(norm),a,b

def analytic(exe,folder):
    jobs=dict(cases())
    def solve(name):
        return run(exe,folder,jobs[name])
    def close(a,b):
        np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-10)

    # Eighty thousand increments, several full turns and a change of feed direction.
    nd,rb=solve('E15')
    ref=np.array(off)
    points=np.array([nd[str(i)][:3] for i in range(1,9)])
    target=(np.array(cube)-ref)@rotation([0.,840.,0.]).T+ref+[0.,-.0051,-.07]
    close(points,target)
    close(rb['90'][0],2.)
    close(rb['90'][4:13].reshape(3,3),np.eye(3))
    length=np.linalg.norm(points[:,None]-points,axis=2)
    close(length,np.linalg.norm(np.array(cube)[:,None]-cube,axis=2))

    # Physical moments include gyroscopic torque. Verify independently of ODB RF/RM.
    nd,rb=solve('E23')
    R=rotation(np.array(omega)*.01)
    I=R@np.diag([30.,39.,15.])@R.T
    close(rb['90'][4:13].reshape(3,3),I)
    close(rb['90'][24:27],np.cross(omega,I@omega))
    close(rb['90'][19],.5*np.dot(omega,I@omega))
    nd,rb=solve('E13')
    close(rb['90'][21:27],[0.,-8.,0.,-8.,0.,-4.])
    nd,rb=solve('E16')
    close(nd['90'][12:15],[0.,0.,2.])
    close(rb['90'][19],.0004)
    # Izz at the corner is 2, so theta(t)=t^2. Evaluate cos(theta)-1 without cancellation.
    nd,_=run(exe,folder,jobs['E16'].replace('0.0001,0.01\n','0.0001,0.004\n'))
    exact=-2*math.sin(.5*.004**2)**2
    for key,idx in [('2',16),('4',17),('6',16),('8',17)]:
        np.testing.assert_allclose(nd[key][idx],exact,rtol=1.e-12,atol=0.)
    for still,spin,count,mean in [('E11','E12',4,22.5),('E18','E17',8,25.)]:
        a,_=solve(still)
        b,_=solve(spin)
        temp=[a[str(k)][15] for k in range(1,count+1)]
        close(temp,[b[str(k)][15] for k in range(1,count+1)])
        close(np.mean(temp),mean)
        if not min(temp)>20. or not max(temp)<30.:
            raise ValueError('missing conduction')

    # Reuse one RP on the mesh, then mix a moving rigid brick with a free tetrahedron.
    embedded=deck(spin=omega).replace('*Node,nset=RP\n90,0.5,0.5,0.5','*Nset,nset=RP\n1')
    nd,rb=run(exe,folder,embedded)
    close(rb['1'][20],7)
    close(nd['1'][15],20.)
    close(nd['2'][:3],rotation(np.array(omega)*.01)[:,0])
    mixed=jobs['E09'].replace('*Rigid Body,ref node=RP2,elset=SECOND\n','')
    mixed=mixed.replace('RP2,1,5,0.\nRP2,6,6,-3.','*Cload\n11,1,.25')
    nd,rb=run(exe,folder,mixed)
    close(nd['11'][15],30.)
    close(rb['90'][0],2.)
    if nd['11'][16]<=0 or len(rb)!=1:
        raise ValueError('lost deformable dynamics')
    src=jobs['E01']
    entry='*Rigid Body,ref node=RP,elset=TOOL'
    for change,msg in [(entry+'\n'+entry,'one unique reference'),
                       (entry+',ISOTHERMAL=YES','unsupported *RIGID BODY'),
                       (entry.replace('=RP','=GRID'),'one reference node'),
                       (entry.replace(',elset=TOOL',''),'REF NODE and ELSET')]:
        run(exe,folder,src.replace(entry,change),msg)
    run(exe,folder,src.replace('RP,1,1,','1,1,1,'),'at the rigid reference node')
    run(exe,folder,mixed.replace('2,11,12,13,14','2,1,12,13,14'),'shared deformable/rigid')
    run(exe,folder,jobs['E09'].replace('elset=SECOND\n*Material','elset=TOOL\n*Material'),
        'overlapping rigid elements')
    print('Analytical, thermal, mixed mesh and invalid-input checks passed.')

def check(exe,folder,refs,report):
    failed=[]
    samples=0
    mismatches=0
    worst_pct=0.
    quantities=0
    nframes=0
    report.writerow(['job','step','time','label','variable','component','Abaqus','DGFEM',
                     'absolute_error','strict_component_pass','field_error_norm','field_ref_norm','field_pass'])
    for name,src in cases():
        if (refs/(name+'.inp')).read_text().splitlines()!=src.splitlines():
            raise ValueError(name+' mismatched INP')
        odb=json.loads((refs/(name+'.json')).read_text())
        worst={}
        count=0
        for key,end,short,field in frames(src,odb):
            nodes,bodies=run(exe,folder,short)
            nframes+=1
            for var,nd,err,norm,a,b in compare(nodes,bodies,field):
                count+=1
                limit=max(1.e-10,1.e-6*norm)
                if norm>1.e-10:
                    worst_pct=max(worst_pct,100*err/norm)
                for i,(x,y) in enumerate(zip(a.flat,b.flat),1):
                    samples+=1
                    diff=abs(x-y)
                    ok=diff<=(1.e-10 if abs(y)<=1.e-10 else abs(y)*1.e-6)
                    if not ok:
                        mismatches+=1
                        print('Component outside strict tolerance',name,end,nd,var,i,x,y,diff)
                    report.writerow([name,key,end,nd,var,i,y,x,diff,ok,err,norm,err<=limit])
                if var not in worst or worst[var][0]<err/limit:
                    worst[var]=(err/limit,nd,key,end,err,norm,a,b)
        bad=[k for k,v in worst.items() if v[0]>1.]
        quantities+=count
        print(name,count,'field FAIL' if bad else 'field PASS')
        for var in bad:
            ratio,nd,key,end,err,norm,a,b=worst[var]
            print(f'  {key} {end:g} {var} {nd} error={err:.6g} norm={norm:.6g}',a,b)
        if bad:
            failed.append(name)
    print('Field failures',failed,'frames',nframes,'quantities',quantities,'peak percent',worst_pct)
    print('Strict component audit',samples-mismatches,'of',samples)
    if (nframes,quantities,samples)!=(145,5800,16050):
        raise ValueError('unexpected frame or measurement coverage')
    return bool(failed or mismatches)

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        exe=Path(sys.argv[1]).resolve()
        analytic(exe,Path(work))
        if len(sys.argv)>2:
            path=Path(sys.argv[3]) if len(sys.argv)>3 else Path(work)/'comparison.csv'
            with path.open('w',newline='') as stream:
                sys.exit(check(exe,Path(work),Path(sys.argv[2]),csv.writer(stream)))
