"""Abaqus Python. Compare matching S4R fields from the flat, sequential INP fixtures and legacy VTK."""
from pathlib import Path
import csv
import sys
import numpy as np
from odbAccess import openOdb


def labels(name):
    nodes, elems = [], []
    target = None
    for line in Path(name+'.inp').read_text().upper().splitlines():
        if line.startswith('**') or not line.strip():
            continue
        if line.startswith('*'):
            target = None
            if line.startswith('*PART,'):
                part = line.split('NAME=')[1].split(',')[0].strip()
            if line.strip() == '*NODE':
                target = nodes
            if line.startswith('*ELEMENT,'):
                assert 'TYPE=S4R' in line
                target = elems
            if line.startswith('*INSTANCE,'):
                inst = line.split('NAME=')[1].split(',')[0].strip()
                for seq in (nodes, elems):
                    for i, (p, n) in enumerate(seq):
                        if p == line.split('PART=')[1].split(',')[0].strip():
                            seq[i] = (inst,n)
        elif target is not None:
            target.append((part,int(line.split(',')[0])))
    return nodes, elems


def read_vtk(path, nn, ne):
    text = path.read_text()
    def array(key, count):
        block = text.split(key,1)[1].splitlines()[1:]
        if block[0].startswith('LOOKUP_TABLE'):
            block = block[1:]
        return np.array(' '.join(block[:count]).split()[:count],float)
    t = array('StepTime 1 1 double',1)[0]
    u = array('VECTORS U double',nn*3).reshape(nn,3)
    pts = array('POINTS ',nn*3).reshape(nn,3)
    text = text.split('CELL_DATA ')[1]
    assert int(text.split()[0]) == ne
    layer = []
    for k in range(1,6):
        if 'SCALARS S_MISES_SP'+str(k)+' ' in text:
            layer.append(array('SCALARS S_MISES_SP'+str(k)+' ',ne))
    mises = np.array(layer).T if layer else array('SCALARS S_MISES ',ne)
    peeq = array('SCALARS PEEQ ',ne) if 'SCALARS PEEQ ' in text else None
    suffix = ['_SP'+str(i+1) for i in range(len(layer))] or ['']
    stress = np.stack([array('TENSORS S'+s+' double',ne*9).reshape(ne,9) for s in suffix],axis=1)
    return t, pts-u, u, mises, peeq, stress


def extract(frame, nodes, elems):
    f = frame.fieldOutputs
    u = {(v.instance.name,v.nodeLabel):v.data for v in f['U'].values}
    result = [np.array([u[k] for k in nodes],float)[:,:3]]
    tensors = {}
    for name in ['S','PEEQ']:
        if name not in f:
            result.append(None)
            continue
        by = {}
        elemset = set(elems)
        for v in f[name].values:
            key = (v.instance.name,v.elementLabel)
            if key not in elemset:
                continue
            if name=='S':
                data = dict(zip(f[name].componentLabels,v.data))
                basis = np.array(v.localCoordSystem,float)[:2]
                local = [[data['S11'],data['S12']],[data['S12'],data['S22']]]
                tensors.setdefault(key,{})[v.sectionPoint.number] = (basis.T @ local @ basis).reshape(9)
            by.setdefault(key,{})[v.sectionPoint.number] = v.mises if name=='S' else v.data
        result.append(np.array([[by[k][i] for i in sorted(by[k])] for k in elems],float))
    result.append(np.array([[tensors[k][i] for i in sorted(tensors[k])] for k in elems]))
    return result


def compare(name, odbname, step, num, out):
    nodes, elems = labels(name)
    stamp, xyz, u, mises, peeq, stress = read_vtk(Path(f'{name}_step{step}_{num}.vtk'),len(nodes),len(elems))
    odb = openOdb(str(Path(odbname+'.odb').resolve()),readOnly=True)
    try:
        inst = odb.rootAssembly.instances
        ref = {(p.name,n.label):n.coordinates for p in inst.values() for n in p.nodes}
        assert np.max(np.abs(xyz-np.array([ref[k] for k in nodes]))) < 2.e-5
        frames = list(odb.steps.values())[step-1].frames
        frame = frames[num]
        ur, sr, pr, tr = extract(frame,nodes,elems)
        print(name, step, num, 'dt_diff',stamp-frame.frameValue,'S',frame.fieldOutputs['S'].values[0].precision,'SP',sr.shape[1])
        if mises.ndim == 2 and sr.shape[1] != mises.shape[1]:
            raise ValueError('Section points differ')
        if mises.ndim == 1:
            tr = tr[np.arange(len(elems)),sr.argmax(axis=1)][:,None,:]
            sr = sr.max(axis=1)
        if pr is not None:
            pr = pr.max(axis=1)
        for field, a, b in [('U',u,ur),('S',stress,tr),('Mises',mises,sr),('PEEQ',peeq,pr)]:
            if a is None and b is None:
                continue
            assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
            keys = nodes if field=='U' else elems
            for part in sorted(set(k[0] for k in keys)):
                ids = [i for i,k in enumerate(keys) if k[0]==part]
                diff = abs(a[ids]-b[ids])
                loc = np.unravel_index(diff.argmax(),diff.shape)
                peak = abs(b[ids]).max()
                err = 100*diff.max()/peak if peak else None
                out.writerow([name,odbname,step,num,part,field,stamp,frame.frameValue,peak,abs(a[ids]).max(),
                              diff.max(),err,keys[ids[loc[0]]][1],'/'.join(str(i+1) for i in loc[1:])])
    finally:
        odb.close()


if __name__ == '__main__':
    with open(sys.argv[1],'w',newline='') as f:
        out = csv.writer(f)
        out.writerow('case,odb,step,frame,instance,field,t_dg,t_ab,peak_ab,peak_dg,max_abs,error_pct,label,component_or_sp'.split(','))
        for spec in sys.argv[2:]:
            if spec == 'matrix':
                for group in ['pull','squeeze','shear','cycle','flex']:
                    for i in range(20):
                        compare(f'{group}{i:02d}', '../matrix/ref'+group, 1, 2, out)
                continue
            name, odbname, step, num = spec.split(':')
            compare(name,odbname,int(step),int(num),out)
