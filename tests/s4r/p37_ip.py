"""Abaqus Python. End-of-step S4R center IP, all five section points, global axes."""
import csv
from pathlib import Path
import numpy as np
from odbAccess import openOdb


def tensor(values, basis, eng):
    a,b,c = values
    if eng:
        c *= .5
    axes = np.array(basis,dtype=float)[:2]
    g = axes.T @ [[a,c],[c,b]] @ axes
    return g[np.triu_indices(3)]


def reference(frame, fields=('S','LE','PEEQ')):
    points = {}
    for name in fields:
        field = frame.fieldOutputs[name]
        for v in field.values:
            key = (v.instance.name,v.elementLabel,v.integrationPoint,v.sectionPoint.number)
            row = points.setdefault(key,{})
            assert name not in row and v.integrationPoint == 1
            if name == 'PEEQ':
                row[name] = np.array([v.data])
                continue
            data = dict(zip(field.componentLabels,v.data))
            vals = [float(data[name+i]) for i in ('11','22','12')]
            row[name] = tensor(vals,v.localCoordSystem,name=='LE')
            if name == 'S':
                row['Mises'] = np.array([v.mises])
    return points


def computed(row):
    axes = [[float(row['E'+i+c]) for c in 'XYZ'] for i in '12']
    s = [float(row['S'+i]) for i in ('11','22','12')]
    e = [float(row['LE'+i]) for i in ('11','22','12')]
    hist = [float(row['RATE_INT'+i]) for i in ('11','22','12')]
    a,b,c = s
    return {'S':tensor(s,axes,False),'LE':tensor(e,axes,True),
            'RATE_INT_vs_LE':tensor(hist,axes,True),
            'Mises':np.array([np.sqrt(a*a-a*b+b*b+3*c*c)]),
            'PEEQ':np.array([float(row['PEEQ'])])}


def compare(group, frame, out, stats):
    ref = reference(frame)
    for n in range(20):
        case = f'{group}{n:02d}'
        with Path(case+'.csv').open() as f:
            rows = [r for r in csv.DictReader(f) if r['kind']=='ELEMENT']
        assert len(rows) == (5 if group != 'flex' else 40*(1+n//5))
        errors = {}
        for r in rows:
            assert abs(float(r['step_time'])-frame.frameValue)<1.e-10
            key = (r['instance'].upper(),int(r['label']),1,int(r['section_point']))
            assert key[0] == case.upper()+'SHELL-1' and 1<=key[3]<=5
            ab = ref.pop(key)
            ab['RATE_INT_vs_LE'] = ab['LE']
            for name, dg in computed(r).items():
                labels = ('11','12','13','22','23','33') if dg.size==6 else ('',)
                for label,x,y in zip(labels,dg,ab[name]):
                    assert np.isfinite(x) and np.isfinite(y)
                    err = abs(x-y)
                    out.writerow([case,*key,name+label,x,y,err])
                    errors.setdefault(name,[]).append((err,abs(y),key[1],key[3],label))
        for name, vals in errors.items():
            peak = max(v[1] for v in vals)
            diff,_,elem,sp,comp = max(vals)
            stats.writerow([case,name,peak,diff,100*diff/peak if peak else '',elem,sp,comp])
    assert not ref


if __name__ == '__main__':
    with open('points.csv','w',newline='') as f, open('errors.csv','w',newline='') as g:
        out, stats = csv.writer(f),csv.writer(g)
        out.writerow('case instance elem ip sp field dg ab abs_diff'.split())
        stats.writerow('case field peak_ab max_abs error_pct elem sp component'.split())
        for group in ('pull','squeeze','shear','cycle','flex'):
            odb = openOdb(str(Path(group+'.odb').resolve()),readOnly=True)
            try:
                compare(group,odb.steps['LOADING'].frames[-1],out,stats)
            finally:
                odb.close()
