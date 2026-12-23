"""P46 J. Run with abaqus python. Read the unmodified FSW ODB, including both step origins."""
import argparse
import csv
import os
from pathlib import Path
import re
import numpy as np
from odbAccess import openOdb

NAMES = ('PLATE1-1', 'PLATE2-1', 'TOOL-1')
NODE = ('NT11', 'U', 'RFL11', 'RF')
CELL = ('S', 'TEMP', 'HFL', 'PEEQ')


def atomic(path, data):
    tmp = path.with_suffix('.tmp')
    with tmp.open('wb') as stream:
        np.savez(stream, **data)
    os.replace(str(tmp), str(path))


def topology(db):
    out = {}
    for i, name in enumerate(NAMES):
        inst = db.rootAssembly.instances[name]
        out['n%d' % i] = np.array([n.label for n in inst.nodes], dtype='i4')
        out['x%d' % i] = np.array([n.coordinates for n in inst.nodes], dtype='f8')
        out['e%d' % i] = np.array([e.label for e in inst.elements], dtype='i4')
        out['c%d' % i] = np.array([e.connectivity for e in inst.elements], dtype='i4')
        for key in ('n', 'e'):
            ids = out[key + str(i)]
            if len(ids) != len(np.unique(ids)):
                raise ValueError('Duplicate labels in '+name)
    return out


def field(f, key, mesh):
    nodal = key in NODE
    blocks = {}
    for b in f.fieldOutputs[key].bulkDataBlocks:
        if not b.data.size:
            continue
        i = NAMES.index(b.instance.name)
        if nodal:
            labels = np.asarray(b.nodeLabels)
        else:
            labels = np.asarray(b.elementLabels)
            if str(b.position) != 'INTEGRATION_POINT' or not np.all(np.asarray(b.integrationPoints)==1):
                raise ValueError('Expected a single integration point')
            if b.localCoordSystem is not None:
                raise ValueError('Unexpected local tensor basis')
        ids = mesh[('n' if nodal else 'e') + str(i)]
        if i in blocks or not np.array_equal(labels, ids):
            raise ValueError('Field order/extent changed: '+key+' '+b.instance.name)
        blocks[i] = np.array(b.data, copy=True)
    expected = 2 if key in ('S', 'PEEQ') else 3
    return np.concatenate([blocks[i] for i in range(expected)])


def contact(f, data):
    fields = f.fieldOutputs
    count = 0
    for k in fields.keys():
        if not k.startswith('CPRESS'):
            continue
        suffix = k[7:]
        side = re.search(r'_SURF-([3456])\b', suffix)
        if not side:
            raise ValueError(k)
        pair = int(side.group(1))-2
        groups = [fields[s+suffix].bulkDataBlocks for s in ('CPRESS ', 'CSHEAR1', 'CSHEAR2')]
        if len(set(map(len, groups))) != 1:
            raise ValueError('Inconsistent contact blocks')
        for p, x, y in zip(*groups):
            if not p.data.size:
                continue
            i = NAMES.index(p.instance.name)
            tag = 'p%d_%d' % (pair, i)
            if tag in data or not all(b.instance.name==p.instance.name and
                    np.array_equal(p.nodeLabels,b.nodeLabels) for b in (x,y)):
                raise ValueError('Mismatched contact faces')
            labels = np.asarray(p.nodeLabels)
            if len(np.unique(labels)) != len(labels):
                raise ValueError('Duplicate contact data')
            data[tag] = np.column_stack((labels, p.data, np.hypot(x.data.astype(float),y.data)))
            count += 1
    if count != 8:
        raise ValueError('Incomplete pair output')


def snapshot(f, mesh):
    data = dict(inc=f.incrementNumber, t=f.frameValue)
    for key in NODE + CELL:
        data[key] = field(f, key, mesh)
    if tuple(f.fieldOutputs['S'].componentLabels) != ('S11','S22','S33','S12','S13','S23'):
        raise ValueError('Check tensor order')
    for key in ('VR', 'RM'):
        b = f.fieldOutputs[key].bulkDataBlocks[0]
        if b.instance.name!='TOOL-1' or b.nodeLabels[-1]!=mesh['n2'][-1]:
            raise ValueError('Reference point has changed')
        data[key] = np.array(b.data[-1], copy=True)
    contact(f, data)
    if not all(np.isfinite(x).all() for x in data.values()):
        raise ValueError('Non-finite ODB result')
    return data


def history(root, db):
    # History and field output have independent clocks. Keep the original history times.
    path = root/'energy.csv'
    with path.with_suffix('.tmp').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('step','name','t','value'))
        for step, block in enumerate(db.steps.values(), 1):
            if not len(block.frames):
                continue
            for region in block.historyRegions.values():
                for name, hist in region.historyOutputs.items():
                    if name.startswith('ALL') or name=='ETOTAL':
                        writer.writerows((step,name,t,y) for t,y in hist.data)
    os.replace(str(path.with_suffix('.tmp')), str(path))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('odb', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--live', action='store_true', help='Read only finished frames, omit last while job runs')
    args = parser.parse_args()
    root = args.out
    root.mkdir(exist_ok=True)
    db = openOdb(str(args.odb.resolve()), readOnly=True)
    try:
        ident = str(args.odb.resolve())+'\n'+str(db.jobData.creationTime)
        stamp = root/'job.txt'
        if stamp.exists() and stamp.read_text() != ident:
            raise ValueError('Use a new directory for a different ODB')
        stamp.write_text(ident)
        mesh = topology(db)
        atomic(root/'mesh.npz',mesh)
        history(root,db)
        steps = [step for step in db.steps.values() if len(step.frames)]
        if not args.live and len(steps)!=2:
            raise ValueError('Missing analysis step')
        for step,block in enumerate(steps,1):
            n = len(block.frames) - int(args.live and step==len(steps))
            print('Step %d, readable frames %d' % (step,n),flush=True)
            if not args.live and (n!=(201,1001)[step-1] or
                    block.frames[-1].incrementNumber!=(10000,70000)[step-1]):
                raise ValueError('Incomplete step')
            for j in range(n):
                path = root/('s%d_%04d.npz' % (step,j))
                if not path.exists():
                    atomic(path,snapshot(block.frames[j], mesh))
                if j%100==0:
                    print(step, j, block.frames[j].incrementNumber,flush=True)
    finally:
        db.close()


if __name__=='__main__':
    main()
