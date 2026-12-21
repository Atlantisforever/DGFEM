"""Abaqus Python, run beside fold.inp with the reference ODB one directory up."""
import csv
from pathlib import Path
import numpy as np
from odbAccess import openOdb
from p37_compare import labels, read_vtk, extract


def metrics(x, ref):
    # Principal stretches from the center surface metric, independent of viewing angle.
    deriv = .25*np.array([[-1,1,1,-1],[-1,-1,1,1]])
    grad = deriv @ ref
    gram = grad @ grad.T
    stretch = np.linalg.svd(np.linalg.solve(np.linalg.cholesky(gram),deriv @ x),
                            compute_uv=False)
    # Absolute out-of-plane alternating mode, normalized by the initial area scale.
    normal = np.cross(*(deriv @ x))
    normal /= np.linalg.norm(normal)
    warp = abs((x[0]-x[1]+x[2]-x[3]) @ normal)/(2*np.linalg.det(gram)**.25)
    return [*stretch,warp]


def report(odb, out):
    nodes, elems = labels('fold')
    inst = 'HALF_ELLIPSOID-1'
    conn = {e.label:e.connectivity for e in odb.rootAssembly.instances[inst].elements}
    index = {key:i for i,key in enumerate(nodes)}
    targets = {354,359,373,377,378,545}
    if Path('frames.csv').exists():
        with open('frames.csv', newline='') as stream:
            for row in csv.DictReader(stream):
                if row['instance'] == inst and row['field'] == 'PEEQ' and row['peak_ab'] != '0.0':
                    targets.add(int(row['label']))
    out.writerow('step frame label solver time peeq stretch_max stretch_min warp'.split())
    for step, obj in enumerate(odb.steps.values(),1):
        for num, frame in enumerate(obj.frames):
            path = Path(f'fold_step{step}_{num}.vtk')
            if not path.exists():
                continue
            t, ref, u, _, p, _ = read_vtk(path,len(nodes),len(elems))
            ur, _, pr, _ = extract(frame,nodes,elems)
            for label in sorted(targets):
                i = elems.index((inst,label))
                ids = [index[inst,n] for n in conn[label]]
                for code, stamp, disp, val in [('DG',t,u,p[i]),('AB',frame.frameValue,ur,pr[i].max())]:
                    x = ref[ids]+disp[ids]
                    out.writerow([step,num,label,code,stamp,val,*metrics(x,ref[ids])])


if __name__ == '__main__':
    odb = openOdb(str(Path('../allfold.odb').resolve()),readOnly=True)
    try:
        with open('local.csv','w',newline='') as stream:
            report(odb,csv.writer(stream))
    finally:
        odb.close()
