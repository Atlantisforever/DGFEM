"""abaqus python p46i_odb.py in a scratch folder with freshly solved P46I jobs."""
import csv
from pathlib import Path
from odbAccess import openOdb
import numpy as np


def blocks(fields, key):
    for b in fields[key].bulkDataBlocks:
        if b.data.size:
            yield b, np.array(b.data, dtype=float, copy=True)


def node(fields, key, label, inst=None):
    for b, x in blocks(fields, key):
        if inst and inst != b.instance.name:
            continue
        loc = np.where(np.array(b.nodeLabels)==label)[0]
        if len(loc):
            return x[loc[0]]
    raise ValueError((key,label,inst))


def sample(tag, f):
    out = {}
    fields = f.fieldOutputs
    for key in ('NT11','RFL11','HFL','TEMP','S','PEEQ','EMSF'):
        if key not in fields:
            continue
        prefix = 'RFL' if key=='RFL11' else key
        out[prefix] = max(float(abs(x).max()) for b,x in blocks(fields,key))
    if tag in ('I02','I03'):
        out['U1'] = float(node(fields,'U',2)[0])
        for key in ('S','HFL'):
            for i,x in enumerate(next(blocks(fields,key))[1][0]):
                out[key+'_'+str(i)] = float(x)
        out['T1'] = float(node(fields,'NT11',1)[0])
        out['T2'] = float(node(fields,'NT11',2)[0])
        out['R1'] = float(node(fields,'RFL11',1)[0])
        return out
    full = tag=='FSW_I'
    axis = 1 if full else 2
    for key in ['U','VR','RF','RM']:
        x = node(fields,key,12423 if full else 90,'TOOL-1' if full else None)
        out[key] = float(x[axis])
        if full and key in ('U','RF'):
            out[key+'Z'] = float(x[2])
    # ODB keeps opposite sides/pairs separate. Report their envelope, never add local components.
    for key in fields.keys():
        if key.startswith('CPRESS'):
            for b,x in blocks(fields,key):
                out['CPRESS'] = max(out.get('CPRESS',0.),float(abs(x).max()))
                out['Pmin'] = min(out.get('Pmin',0.),float(x.min()))
                out['Pmax'] = max(out.get('Pmax',0.),float(x.max()))
        if key.startswith('CSHEAR1'):
            other = 'CSHEAR2'+key[7:]
            for (a,x),(b,y) in zip(blocks(fields,key),blocks(fields,other)):
                assert a.instance.name==b.instance.name and np.array_equal(a.nodeLabels,b.nodeLabels)
                out['CSHEAR'] = max(out.get('CSHEAR',0.),float(np.hypot(x,y).max()))
    assert 'CPRESS' in out and 'CSHEAR' in out
    return out


def records():
    for name in [f'I{i:02}' for i in range(1,15)]+['FSW_I']:
        db = openOdb(str(Path(name+'.odb').resolve()),readOnly=True)
        try:
            for step, block in enumerate(db.steps.values(),1):
                for j,f in enumerate(block.frames):
                    row = dict(case=name,step=step,frame=j,inc=f.incrementNumber,t=f.frameValue)
                    row.update(sample(name,f))
                    yield row
        finally:
            db.close()


if __name__=='__main__':
    rows = list(records())
    keys = ['case','step','frame','inc','t']
    keys.extend(sorted(set().union(*rows)-set(keys)))
    with open('p46i_reference.csv','w',newline='',encoding='ascii') as stream:
        writer = csv.DictWriter(stream,fieldnames=keys,lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows),'frames')
