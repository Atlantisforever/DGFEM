"""Independent CPRESS/CNORMF probe. Run with abaqus python, never as the full J reference."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np


def prepare(src, dest):
    data = src.read_bytes()
    if hashlib.sha256(data).hexdigest()!='b559a0492b0b5cd93d7d3424939d8a24179ad0b2202b7fe22d4c1c0b8dd459a7':
        raise ValueError('Use the original stage J input')
    data = data.replace(b'\r\n',b'\n').split(b'** OUTPUT REQUESTS')[0]
    for a,b in [(b'0.0001, 1.\n',b'0.0001, 0.07\n'),
                (b'cross section=10000, number interval=100\n',b'cross section=10000, number interval=7\n')]:
        if data.count(a)!=1:
            raise ValueError('Check step and rolling frequency')
        data = data.replace(a,b)
    data += (b'*Output, field, number interval=700, time marks=NO\n'
             b'*Contact Output\nCSTRESS, CFORCE\n*End Step\n')
    with dest.open('xb') as fp:
        fp.write(data)


def values(frame, key, side, inst, label):
    name = key.ljust(8)+' ASSEMBLY_SURF-%d/ASSEMBLY_MAS'%side
    field = frame.fieldOutputs[name]
    for b in field.bulkDataBlocks:
        if b.instance.name==inst:
            loc = np.flatnonzero(np.asarray(b.nodeLabels)==label)
            if len(loc)==1:
                return np.asarray(b.data[loc[0]]).ravel()
    raise ValueError((name,inst,label))


def extract(path, dest, base):
    from odbAccess import openOdb
    db = openOdb(str(path.resolve()),readOnly=True)
    try:
        hits = set()
        with dest.with_suffix('.tmp').open('w',newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(('inc','t','instance','label','CPRESS','CNORMF1','CNORMF2','CNORMF3'))
            for f in db.steps['Step-1'].frames:
                n = f.incrementNumber
                if n<500 or n>700:
                    continue
                for i,label in enumerate((30414,138)):
                    name = 'PLATE%d-1'%(i+1)
                    cp = values(f,'CPRESS',i+3,name,label)[0]
                    force = values(f,'CNORMF',i+3,name,label)
                    if n%50==0:
                        with np.load(base/('s1_%04d.npz'%(n//50))) as ref:
                            domain = ref['p%d_%d'%(i+1,i)]
                            x = domain[domain[:,0]==label,1]
                            if len(x)!=1 or not np.isclose(x[0],cp,rtol=1.e-6,atol=1.e-10):
                                raise ValueError(('Pressure mismatch with full model',n,cp,x))
                            print(n,name,'CPRESS difference from full job (Pa)',float(cp)-x[0])
                        hits.add((i,n))
                    writer.writerow((n,n*.0001,name,label,float(cp),*map(float,force)))
        if len(hits)!=10:
            raise ValueError(('Missing original sample',hits))
        dest.with_suffix('.tmp').replace(dest)
    finally:
        db.close()


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('input',type=Path)
    parser.add_argument('target',type=Path)
    parser.add_argument('--reference',type=Path)
    args = parser.parse_args()
    if args.reference:
        extract(args.input,args.target,args.reference)
    else:
        prepare(args.input,args.target)
