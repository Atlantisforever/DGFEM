import sys, math
def read(path):
    rows={}
    for line in open(path):
        i,k,n,*values=line.split()
        key=(int(i),k,int(n))
        assert key not in rows
        rows[key]=list(map(float,values))
    return rows

failed=False
for job in sys.argv[1:]:
    ref=read(job+'.ref')
    new=read(job+'.out')
    fields=['NT11','HFL','TEMP']
    if job in ('motion','second','frozen','free'):
        fields+=['S','U','RF']
    else: fields.append('RFL11')
    for f in fields:
        keys={k for k in ref if k[1]==f}
        assert keys and keys=={k for k in new if k[1]==f}
        assert {k[0] for k in keys}==set(range(6))
        entries=[]
        for key in keys:
            assert len(ref[key])==len(new[key])
            for a,b in zip(ref[key],new[key]):
                assert math.isfinite(a) and math.isfinite(b)
                entries.append((abs(a-b),key,a,b))
        err=max(entries)
        rel=max((d/abs(a)*100,k,a,b) for d,k,a,b in entries if abs(a)>1.e-10) if any(abs(a)>1.e-10 for d,k,a,b in entries) else (0.,)
        zero=max([d for d,k,a,b in entries if abs(a)<=1.e-10]+[0.])
        print(job,f,len(entries),'abs %.9g rel%% %.9g zero %.9g'%(err[0],rel[0],zero))
        if rel[0]>1.e-4 or zero>1.e-10:
            print('FAIL',err,rel)
            failed=True

a=read("second.out")
b=read("brick.out")
for f in ("S","RF","U"):
    diff=[abs(x-y) for k in b if k[1]==f for x,y in zip(a[k],b[k])]
    print("C3D8RT vs C3D8R",f,max(diff))
    assert max(diff)<1.e-12
sys.exit(int(failed))
