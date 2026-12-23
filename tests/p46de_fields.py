"""Continuous-run audit. Python with VTK and NumPy.
Usage: p46de_fields.py DGFEM.exe <test_D> <test_E>
Inputs are read-only ODB extracts. The production solver runs on temporary copies.
"""
import csv
import json
import math
from collections import Counter
from pathlib import Path
import sys
import numpy as np
from p46e_check import rotation
from p46e_vtk import solve


def audit(stats, field, actual, reference):
    if len(actual) != len(reference):
        raise ValueError(field + ' component count')
    err = math.dist(actual, reference)
    norm = math.hypot(*reference)
    if not math.isfinite(err + norm):
        raise ValueError(field + ' non-finite result')
    stats['fields'] += 1
    if err > max(1.e-10, 1.e-6*norm):
        stats['field_fail'] += 1
    for i,(x,y) in enumerate(zip(actual,reference),1):
        stats['components'] += 1
        if abs(x-y) > (1.e-10 if abs(y)<=1.e-10 else abs(y)*1.e-6):
            stats['strict_fail'] += 1
            comp = ('11','22','33','12','13','23')[i-1] if field in ('S','PE') else str(i)
            stats[field+comp] += 1


def solid(exe, folder, transfer=False):
    # These fixtures have consecutive original element labels, in connectivity order.
    name = 'transfer' if transfer else 'jc_paths'
    fields = 'transfer_ref.csv' if transfer else 'abaqus.csv'
    frames = solve(exe,name,(folder/(name+'.inp')).read_text())
    counts = [10,4,3] if transfer else [10,10]
    times = [.0001,.00005,.0001] if transfer else [.0001,.0001]
    assert len(frames) == sum(counts)+len(counts)
    history = []
    elapsed = 0.
    for step,n in enumerate(counts,1):
        for j in range(n+1):
            frame = frames[step,j]
            assert frame['Increment'] == [j]
            assert math.isclose(frame['TimeValue'][0],elapsed+j*times[step-1],abs_tol=1.e-14)
            if j:
                history.append(frame)
            elif step>1:
                # The new step's initial state is not a new material increment.
                for k in ('U','S','PEEQ','PE','PENER','YIELDS','NT11','RFL'):
                    if k in history[-1]:
                        assert frame[k] == history[-1][k], (step,k)
        elapsed += n*times[step-1]
    if not transfer:
        with (folder/'cases.csv').open() as inp:
            for row in csv.DictReader(inp):
                i = int(row['id'])-1
                if row['group']=='FSW':
                    # All three shear components vanish for this homogeneous axial motion.
                    for f in history:
                        assert all(f['S'][i][k]==0. for k in (1,2,5)), (i,f['S'][i])
                if row['group']=='thermal':
                    theta = max(0.,(float(row['T'])-20.)/980.)
                    initial = 100.*(1.-theta**float(row['m']))
                    assert math.isclose(frames[1,0]['YIELDS'][i],initial,rel_tol=1.e-12)
    stats = Counter()
    ids = {int(label):i for i,label in enumerate(frames[1,0]['ExternalNodeId'])}
    assert len(ids)==len(frames[1,0]['ExternalNodeId'])
    seen = set()
    with (folder/fields).open() as inp:
        for t,key,label,*values in csv.reader(inp):
            assert 1<=int(t)<=len(history) and (t,key,label) not in seen, (t,key,label)
            seen.add((t,key,label))
            f = history[int(t)-1]
            i = ids[int(label)] if key in ('U','NT11','RFL11') else int(label)-1
            var = {'Mises':'S_MISES','RFL11':'RFL'}.get(key,key)
            value = f[var][i]
            if key in ('S','PE'):
                # VTK tensors use physical shear, ODB PE reports engineering shear.
                scale = 2. if key=='PE' else 1.
                assert all(value[a]==value[b] for a,b in ((1,3),(2,6),(5,7)))
                value = [value[0],value[4],value[8],scale*value[1],scale*value[2],scale*value[5]]
            elif not isinstance(value,tuple):
                value = [value]
            audit(stats,key,value,list(map(float,values)))
    return stats


def rigid(exe, folder):
    stats = Counter()
    for j in range(1,28):
        name = f'E{j:02d}'
        text = (folder/(name+'.inp')).read_text()
        steps = text.split('*Step,')[1:]
        frames = solve(exe,name,text)
        odb = json.loads((folder/(name+'.json')).read_text())
        assert len(frames)==len(odb)==6*len(steps)
        initial = frames[1,0]
        for idx,((s,k),f) in enumerate(sorted(frames.items())):
            assert (s,k)==(idx//6+1,idx%6) and f['Frame']==[idx]
            key,time,ref = odb[idx]
            assert 'name='+key in steps[s-1].splitlines()[0], (name,key,s,k)
            assert math.isclose(f['StepTime'][0],time,rel_tol=1.e-7), (name,key,s,k)
            seen = set()
            assert f['ModelNodeId']==initial['ModelNodeId']
            for i,label in enumerate(f['ExternalNodeId']):
                node = str(int(label))
                if name=='E27':
                    # Two copies of the unit cube, placed at x=0 and x=3.
                    node = ('A.' if initial['xyz'][i][0]<2. else 'B.')+node
                assert node not in seen, (name,s,k,node)
                seen.add(node)
                fields = ['U','V','A']
                if f['RigidReference'][i]:
                    fields.extend(['UR','VR','AR','RF','RM'])
                if f['NT11_VALID'][i]:
                    fields.append('NT11')
                for var in fields:
                    a,b = f[var][i],ref[var][node]
                    if var=='UR':
                        a,b = rotation(np.array(a)).ravel(),rotation(np.array(b)).ravel()
                    if var=='NT11':
                        a = [a]
                    audit(stats,var,a,b)
            assert seen == set(ref['U'])
    return stats


if __name__=='__main__':
    exe,d,e = map(Path,sys.argv[1:])
    results = [('D',solid(exe.resolve(),d),86240),
               ('D mm',solid(exe.resolve(),d/'mm'),10560),
               ('D transfer',solid(exe.resolve(),d/'audit',True),3978),
               ('E',rigid(exe.resolve(),e),19260)]
    failed = False
    for name,stats,expected in results:
        print(name,dict(stats))
        if stats['components']!=expected or stats['strict_fail'] or stats['field_fail']:
            failed = True
    sys.exit(int(failed))
