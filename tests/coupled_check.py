import math
from pathlib import Path
def check(name,inc):
    failed=False
    count=0
    vals={}
    label=name
    if inc:
        label+='.'+str(inc)
        frames=[line.split() for line in Path(name+'.frames').read_text().splitlines()]
        (last,local,total),=[row for row in frames if int(row[0])==inc]
    else:
        last,local,total=Path(name+'.time').read_text().split()
    for row in Path(name+'.ref').read_text().splitlines():
        i,k,n,*data=row.split()
        if i!=last:continue
        if (k,n) in vals:raise ValueError((name,'duplicate reference',k,n))
        vals[k,n]=list(map(float,data))
    found={}
    for row in Path(label+'.result').read_text().splitlines():
        k,n,*data=row.split()
        if (k,n) in found:raise ValueError((name,'duplicate result',k,n))
        found[k,n]=list(map(float,data))
    times=found.pop(('TIME','0'))
    if len(times)!=2 or not all(math.isclose(t,float(r),rel_tol=1e-7,abs_tol=1e-14)
                                for t,r in zip(times,(local,total))):
        raise ValueError((name,'frame time mismatch',times,local,total))
    fields=('U','S','NT11','RFL11','HFL','TEMP')
    if name=='locked':fields+=('RF',)
    if set(found)!={a for a in vals if a[0] in fields}:raise ValueError((name,'field mismatch'))
    for f in fields:
        dif=[]
        for key,row in found.items():
            if key[0]!=f:continue
            if len(row)!=len(vals[key]):raise ValueError((name,'component count',key))
            for a,b in zip(vals[key],row):
                if not (math.isfinite(a) and math.isfinite(b)):raise ValueError((name,'nonfinite',key))
                err=abs(a-b)
                dif.append((err/abs(a)*100 if abs(a)>1e-10 else 0,err,key,a,b))
                if err>(1e-10 if abs(a)<=1e-10 else abs(a)*1e-6):
                    print('FAIL',label,key,a,b)
                    failed=True
        worst=max(dif)
        count+=len(dif)
        print(label,f,len(dif),'rel%',worst[0],'abs',max(d[1] for d in dif))
    if failed:raise ValueError((label,'tolerance exceeded'))
    return count

if __name__=='__main__':
    total=0
    for name in ('shared','isolated','source','double','mixed','locked','pull','carry','reset','change','jump',
                 'total','hold','unlocked','dilate','exchange','limit'):
        total+=check(name,0)
        if name not in ('limit','dilate'):
            for inc in range(1,5):total+=check(name,inc)
    for name in ('longheat','secant','diffuse'):
        total+=check(name,0)
        for inc in range(50,1000,50):total+=check(name,inc)
    # 防止参考文件与待测文件同时缺少相同节点或单元而误判为通过。
    if total!=24190:raise ValueError(('unexpected component count',total))
    print('PASS',total)
