"""Abaqus Python: compare the two-instance fold at the final time, without VTK."""
import csv
import sys
from pathlib import Path
import numpy as np
from odbAccess import openOdb
from p37_ip import computed, reference


def compare(path, frame):
    fields = ('S','PEEQ','LE') if 'LE' in frame.fieldOutputs.keys() else ('S','PEEQ')
    pts = reference(frame, fields)
    nodes = {(v.instance.name,v.nodeLabel): np.array(v.data) for v in frame.fieldOutputs['U'].values}
    env = {}
    errors = {}

    def record(inst, field, label, sp, dg, ab):
        assert dg.shape == ab.shape and np.isfinite(dg).all() and np.isfinite(ab).all()
        vals = errors.setdefault((inst,field),[])
        vals.append((abs(dg-ab).max(),label,sp,abs(ab).max(),abs(dg).max()))

    with open(path) as src:
        for r in csv.DictReader(src):
            assert abs(float(r['step_time'])-frame.frameValue)<1.e-8
            inst, label, sp = r['instance'].upper(), int(r['label']), int(r['section_point'])
            if r['kind']=='NODE':
                u = np.array([float(r['U'+i]) for i in '123'])
                record(inst,'U',label,0,u,nodes.pop((inst,label)))
                continue
            dg = computed(r)
            ab = pts.pop((inst,label,1,sp))
            for field in (*fields,'Mises'):
                record(inst,field,label,sp,dg[field],ab[field])
            env.setdefault((inst,label),[]).append([dg['PEEQ'][0],ab['PEEQ'][0]])
    assert not pts and not nodes
    for (inst,label),pairs in env.items():
        assert len(pairs)==5
        x,y = np.max(pairs,axis=0)
        record(inst,'PEEQ_env',label,0,np.array([x]),np.array([y]))
    with open(Path(path).with_suffix('.errors.csv'),'w',newline='') as out:
        writer = csv.writer(out)
        writer.writerow('instance field count label sp peak_ab peak_dg max_abs pct'.split())
        for (inst,field),v in sorted(errors.items()):
            diff,label,sp,_,_ = max(v)
            peak = max(a[3] for a in v)
            row = [inst,field,len(v),label,sp,peak,max(a[4] for a in v),diff,100*diff/peak if peak else '']
            writer.writerow(row)
            print(inst,field,label,sp,row[-1])


if __name__=='__main__':
    odb = openOdb(str(Path(sys.argv[1]).resolve()),readOnly=True)
    try:
        for path in sys.argv[2:]:
            print(path)
            compare(path,odb.steps['ELLIPSOID_FOLD'].frames[-1])
    finally:
        odb.close()
