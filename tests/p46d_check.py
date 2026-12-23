"""Compare each component at every physical increment. Run in jc_paths directory."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

def run(exe):
    source=Path('jc_paths.inp').read_text()
    first,second=source.split('*Step,name=LOAD2')
    results={}
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'path.inp'
        for t in range(1,21):
            stop=(t-1)%10+1
            start=first+'*Step,name=LOAD2' if t>10 else ''
            active=second if t>10 else first
            path.write_text(start+active.replace('0.0001,0.001\n', '0.0001,%.8f\n'%(stop*.0001)))
            proc=subprocess.run([exe,str(path)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if proc.returncode:
                raise RuntimeError(proc.stdout[-1200:])
            for line in proc.stdout.decode('utf8','replace').splitlines():
                if line.startswith("FIELD "):
                    _,key,i,*values=line.split()
                    if key!="RFL11":
                        results[t,key,int(i)]=list(map(float,values))
                elif line.startswith("NODE "):
                    _,i,*fields=line.split()
                    values=[float(f.split('=')[1]) for f in fields]
                    results[t,'U',int(i)]=values[:3]
                    results[t,'NT11',int(i)]=values[3:]
    return results

def mises(s):
    x,y,z,xy,xz,yz=s
    return math.sqrt(.5*((x-y)**2+(y-z)**2+(z-x)**2)+3*(xy*xy+xz*xz+yz*yz))

def check(exe):
    with open('cases.csv') as stream:
        cases={int(row['id']):row for row in csv.DictReader(stream)}
    nodes={n:i for i,row in cases.items() for n in range(int(row['first']),int(row['last'])+1)}
    si=any(row['group']=='FSW' and float(row['B'])>1.e6 for row in cases.values())
    with open('abaqus.csv') as stream:
        ref={(int(t),k,int(i)):list(map(float,v)) for t,k,i,*v in csv.reader(stream)}
    got=run(exe)
    # 直接取 ODB 积分点 MISES 历史，避免单精度正应力相减损失有效位。
    for t in range(1,21):
        for i in cases:
            calc=mises(got[t,"S",i])
            if not math.isclose(calc,got[t,"Mises",i][0],rel_tol=1.e-12,abs_tol=1.e-10):
                raise ValueError("inconsistent DGFEM invariant")
    if ref.keys()!=got.keys() or len(ref)!=20*(8*len(cases)+2*len(nodes)):
        raise ValueError("field coverage mismatch: "+str(list(ref.keys()^got.keys())[:8]))
    # 隔热、均匀单轴拉伸：热容为 2，上一增量的塑性热在当前温度上体现。
    heat_err=0.
    for i,row in cases.items():
        if row['group']!='adiabatic':
            continue
        beta=float(row['beta'])
        node=int(row['first'])
        for t in range(2,21):
            temp=got[t,'NT11',node][0]-got[t-1,'NT11',node][0]
            if t==2:
                heat_err=max(heat_err,abs(temp))
                continue
            dp=got[t-1,'PEEQ',i][0]-got[t-2,'PEEQ',i][0]
            flow=.5*(got[t-1,'YIELDS',i][0]+got[t-2,'YIELDS',i][0])
            vol=1.+(t-1)*.0001*float(row['speed'])
            heat_err=max(heat_err,abs(2.*temp-beta*dp*flow*vol))
    if any(row['group']=='adiabatic' for row in cases.values()):
        print('adiabatic heat residual',heat_err)
    if heat_err>1.e-10:
        raise ValueError("plastic heat balance")
    bad=set()
    raw_bad=set()
    raw_count=0
    peaks={}
    counts={}
    with open('comparison.csv','w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['increment','case','group','type','field','label','component','reference','dgfem','absolute','relative_pct','pass','pass_with_stress_MPa'])
        for (t,k,i),values in sorted(ref.items()):
            case=nodes[i] if k in ('U','NT11') else i
            row=cases[case]
            measured=got[t,k,i]
            if len(measured)!=len(values): raise ValueError(k)
            for j,(x,y) in enumerate(zip(values,measured)):
                if not math.isfinite(x+y): raise ValueError('nonfinite values')
                diff=abs(x-y)
                pct=None if abs(x)<=1.e-10 else diff/abs(x)*100
                ok=diff<=1.e-10 if pct is None else pct<=1.e-4
                raw=[t,case,row['group'],row['kind'],k,i,j+1,x,y,diff,pct,ok]
                if not ok:
                    raw_bad.add(case)
                    raw_count+=1
                # SI 板材以 Pa 输入，同时给出统一到 MPa 后的验收，保留原始 Pa 判定。
                if si and row["group"]=="FSW" and k in ("S","Mises","PENER","YIELDS"):
                    if abs(x/1.e6)<=1.e-10:
                        pct=None
                        ok=diff/1.e6<=1.e-10
                writer.writerow(raw+[ok])
                if not ok:
                    bad.add(case)
                    counts[k]=counts.get(k,0)+1
                if pct is not None and (k not in peaks or pct>peaks[k][0]):
                    peaks[k]=(pct,case,t,j+1,x,y)
    for key in sorted(peaks):print(key,counts.get(key,0),peaks[key])
    print('original units failed',sorted(raw_bad),'components',raw_count)
    print('MPa check' if si else 'as input',len(cases)-len(bad),'of',len(cases),'passed')
    return int(bool(raw_bad or bad))

if __name__=='__main__':
    sys.exit(check(str(Path(sys.argv[1]).resolve())))
