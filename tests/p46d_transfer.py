"""Three steps, variable dt, held motion, prescribed temperature and free heating."""
import csv
from pathlib import Path
import sys
import subprocess
import tempfile

steps=[("LOAD",.0001,10,2.),("FAST",.00005,4,3.),("HOLD",.0001,3,0.)]
cube=[(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
nodes={}
conn={}
for i in range(1,7):
    conn[i]=[]
    for x,y,z in (cube if i%2 else [cube[a] for a in (0,1,3,4)]):
        label=len(nodes)+1
        nodes[label]=(i,x,y,z)
        conn[i].append(label)

def deck(end=17):
    lines=["*Heading","P46 D transfer audit","*Physical Constants,absolute zero=-273.15","*Node,nset=ALL"]
    for label,(i,x,y,z) in nodes.items():
        lines.append(f"{label},{x+2*i},{y},{z}")
    for i,ids in conn.items():
        kind="C3D8RT" if i%2 else "C3D4T"
        lines.extend([f"*Element,type={kind},elset=E{i}",",".join(map(str,[i]+ids)),
                      f"*Solid Section,elset=E{i},material=JC",","])
    lines.extend(["*Material,name=JC","*Density","2.,","*Elastic","200000.,0.3",
                  "*Plastic,hardening=JOHNSON COOK","100.,50.,.5,1.,1000.,20.",
                  "*Rate Dependent,type=JOHNSON COOK",".05,.001",
                  "*Conductivity","1.,","*Specific Heat","1.,","*Inelastic Heat Fraction",".6,",
                  "*Initial Conditions,type=TEMPERATURE","ALL,20."])
    for name,dt,n,v in steps:
        lines.extend([f"*Step,name={name},nlgeom=YES","*Dynamic Temperature-Displacement,Explicit,Direct User Control",
                      f"{dt},{dt*min(n,end):.12g}","*Bulk Viscosity","0.,0.",
                      "*Boundary,type=VELOCITY","ALL,2,3,0."])
        for label,(i,x,y,z) in nodes.items():
            lines.append(f"{label},1,1,{v*x}")
        lines.append("*Boundary")
        for label,(i,x,y,z) in nodes.items():
            if i in (3,4) or (i>=5 and not x):
                lines.append(f"{label},11,11,20.")
        lines.extend([f"*Output,field,number interval={n}","*Node Output","NT,RFL,U",
                      "*Element Output","S,PEEQ,TEMP,PENER","*End Step"])
        end-=n
        if end<=0:
            break
    return "\n".join(lines)+"\n"

def extract():
    from odbAccess import openOdb
    from abaqusConstants import DOUBLE_PRECISION
    odb=openOdb("transfer.odb",readOnly=True)
    try:
        with open("transfer_ref.csv","w",newline="") as f:
            w=csv.writer(f)
            t=0
            for name,dt,n,v in steps:
                step=odb.steps[name]
                assert len(step.frames)==n+1
                for k in range(1,n+1):
                    frame=step.frames[k]
                    assert abs(frame.frameValue-k*dt)<1.e-9
                    t+=1
                    for key in ("PEEQ","PENER","TEMP","S","U","NT11","RFL11"):
                        for val in frame.fieldOutputs[key].values:
                            value=val.dataDouble if val.precision==DOUBLE_PRECISION else val.data
                            label=val.nodeLabel if key in ("U","NT11","RFL11") else val.elementLabel
                            components=list(map(float,value)) if hasattr(value,'__len__') else [float(value)]
                            w.writerow([t,key,label]+components)
    finally:
        odb.close()

def run(exe):
    results={}
    with tempfile.TemporaryDirectory() as folder:
        for t in range(1,18):
            path=Path(folder)/"audit.inp"
            path.write_text(deck(t))
            p=subprocess.run([exe,str(path)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if p.returncode:
                raise RuntimeError(p.stdout[-1000:])
            for line in p.stdout.decode("utf8","replace").splitlines():
                if line.startswith("FIELD "):
                    _,key,i,*values=line.split()
                    results[t,key,int(i)]=list(map(float,values))
                elif line.startswith("NODE "):
                    _,i,*fields=line.split()
                    vals=[float(f.split('=')[1]) for f in fields]
                    results[t,'U',int(i)]=vals[:3]
                    results[t,'NT11',int(i)]=vals[3:]
    failures={}
    count=0
    with open('transfer_ref.csv') as f,open('transfer_check.csv','w',newline="") as out:
        w=csv.writer(out)
        w.writerow(["increment","key","id","component","reference","dgfem","diff","pass"])
        seen=set()
        for t,key,i,*vals in csv.reader(f):
            idx=(int(t),key,int(i))
            measured=results[idx]
            if idx in seen or len(measured)!=len(vals):
                raise ValueError(idx)
            seen.add(idx)
            for j,value in enumerate(vals):
                x=float(value)
                y=measured[j]
                count+=1
                diff=abs(x-y)
                ok=diff<=(1.e-10 if abs(x)<=1.e-10 else 1.e-6*abs(x))
                w.writerow([t,key,i,j+1,x,y,diff,ok])
                if not ok:
                    failures[key]=failures.get(key,0)+1
        if len(seen)!=17*(4*len(conn)+3*len(nodes)):
            raise ValueError("incomplete coverage")
    print("components",count,"failures",failures)
    return int(bool(failures))

if __name__=="__main__":
    if sys.argv[1]=="generate":
        Path("transfer.inp").write_text(deck())
    elif sys.argv[1]=="extract":
        extract()
    else:
        sys.exit(run(str(Path(sys.argv[1]).resolve())))
