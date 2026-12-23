"""Build an offline J report solely from verified pairs. Partial runs are never marked complete."""
import argparse
import base64
import csv
from pathlib import Path
import json
import zlib

import numpy as np

import p46j_check as audit


def load_rows(root, out, prefix, partial):
    rows = []
    for step,count in enumerate(audit.COUNTS,1):
        for j in range(count):
            tag = 's%d_%04d' % (step,j)
            path = out/(tag+'.json')
            if partial and not path.exists():
                return rows
            row = json.loads(path.read_text())
            audit.check(row['step']==step and row['frame']==j,'Unexpected frame index')
            audit.check(row['inc']==audit.FREQ[step-1]*j,'Unexpected output time')
            paths = (root/'reference'/(tag+'.npz'),root/f'{prefix}_step{step}_{j}.vtk',Path(audit.__file__))
            audit.check(row['stamp']==[p.stat().st_mtime_ns for p in paths], 'Stale check '+tag)
            audit.check(len(row['metrics'])==43 and len(row['hot'])==6,'Incomplete field checks')
            audit.check(abs(row['t']-(step-1+row['inc']*audit.DT))<1.e-11,'Incorrect total time')
            rows.append(row)
    if not partial:
        audit.check((out/'index.json').exists(),'Finish VTK validation first')
        audit.check(len(rows)==1202 and rows[-1]['t']==8.,'Missing endpoint')
    return rows


def integrate(rows):
    # Estimate only prescribed RP work at output frequency. Do not substitute it for ALLWK.
    previous = None
    work = 0.
    for r in rows:
        m = r['metrics']
        if previous is not None:
            old = previous['metrics']
            for direction in ('2','3'):
                u = 'RP.U'+direction
                f = 'RP.RF'+direction
                work += .5*(old[f][1]+m[f][1])*(m[u][1]-old[u][1])
            w0 = old['RP.VR2'][1]*old['RP.RM2'][1]
            w1 = m['RP.VR2'][1]*m['RP.RM2'][1]
            work += .5*(r['t']-previous['t'])*(w0+w1)
        previous = r
        solver = r['solver']
        solver['rp_work'] = work
        solver['thermal_other'] = solver['vtk_enthalpy']-solver['CFRICHEAT']-solver['CFRICADJ']
        solver['mech_other'] = work+solver['MS_WORK']-(solver['ALLKE']-rows[0]['solver']['ALLKE'])-solver['CFRICWORK']


def maps(rows, out, root):
    with np.load(root/'reference/mesh.npz') as mesh:
        xyz = np.vstack([mesh['x0'],mesh['x1']])
    top_ids = audit.surface(xyz)
    nz,nx = top_ids.shape
    x = xyz[top_ids[0],0]*1000.
    z = -xyz[top_ids[:,0],2]*1000.
    # Map to physical distance. The two coincident seam columns belong to different plates.
    half = nx//2
    tx = (np.arange(510)+.5)*100./510.-50.
    tz = (np.arange(505)+.5)*100./505.
    px = np.r_[np.abs(tx[:255,None]-x[:half]).argmin(axis=1),
               half+np.abs(tx[255:,None]-x[half:]).argmin(axis=1)]
    py = np.abs(tz[:,None]-z).argmin(axis=1)
    audit.check(np.all(np.diff(px)>=0) and np.all(np.diff(py)>=0) and
                px[254]==half-1 and px[255]==half, 'Invalid plate orientation')
    # Two passes keep the working set independent of the number of full-resolution frames.
    paths = [out/('s%d_%04d.npy'%(r['step'],r['frame'])) for r in rows]
    lo,hi,err = np.inf,-np.inf,0.
    for path in paths:
        top = np.load(path)
        audit.check(top.shape==(2,nz,nx) and np.all(np.isfinite(top)), 'Invalid surface')
        lo = min(lo,float(top.min()))
        hi = max(hi,float(top.max()))
        err = max(err,float(np.abs(top[0]-top[1]).max()))
    encoder = zlib.compressobj(5)
    data = bytearray()
    for path in paths:
        top = np.load(path)
        diff = np.abs(top[0]-top[1])
        # Quantization is confined to display. Compute the difference before encoding.
        field = np.empty((3,nz,nx),dtype='<u2')
        field[:2] = np.rint(65535*(top-lo)/max(hi-lo,1.e-30))
        field[2] = np.rint(65535*diff/max(err,1.e-30))
        data.extend(encoder.compress(field.tobytes()))
    data.extend(encoder.flush())
    return dict(min=lo,max=hi,err=err,cols=nx,rows=nz,px=px.tolist(),py=py.tolist(),
                raw=base64.b64encode(data).decode('ascii'))


def export_curves(rows, path):
    with path.open('w',newline='',encoding='utf8') as fp:
        wr = csv.writer(fp)
        wr.writerow(('step','frame','inc','t','metric','odb_signed_peak','vtk_signed_peak',
                     'max_absolute_difference','label','component','odb_at_diff','vtk_at_diff'))
        for r in rows:
            for key,pair in r['metrics'].items():
                wr.writerow((r['step'],r['frame'],r['inc'],r['t'],key,*pair))
    with path.with_name(path.stem+'_energy.csv').open('w',newline='',encoding='utf8') as fp:
        keys = sorted(set().union(*(r['energy'] for r in rows)))
        wr = csv.writer(fp)
        solver = list(rows[0]['solver'])
        headers = [k if k.endswith('_enthalpy') else 'dgfem_'+k for k in solver]
        wr.writerow(['step','inc','t']+['abaqus_'+k for k in keys]+headers)
        for r in rows:
            wr.writerow([r['step'],r['inc'],r['t']]+[r['energy'].get(k) for k in keys]+[r['solver'][k] for k in solver])
    with path.with_name(path.stem+'_hotspots.csv').open('w',newline='',encoding='utf8') as fp:
        wr = csv.writer(fp)
        wr.writerow(('step','inc','t','instance','source','label','temperature','x','y','z'))
        for r in rows:
            for name in audit.NAMES:
                for i,source in enumerate(('Abaqus','DGFEM')):
                    wr.writerow((r['step'],r['inc'],r['t'],name,source,*r['hot'][name+str(i)]))


def build(root, prefix, dest, partial):
    audit.configure(root)
    out = root/(prefix+'_checks')
    rows = load_rows(root,out,prefix,partial)
    audit.check(len(rows)>1, 'Need at least two verified frames')
    # Re-read the independent history, as its sampling may differ from the field clock.
    hist = audit.load_energy(root)
    for row in rows:
        record = hist.get((row['step'],row['inc']),{})
        row['energy'] = record
        for key,dkey in [('ALLFD','CFRICWORK'),('ALLKE','ALLKE')]:
            if key in record:
                a,b = record[key],row['solver'][dkey]
                row['metrics']['MODEL.'+key] = [a,b,abs(a-b),0,0,a,b]
        row.pop('stamp',None)
    integrate(rows)
    if not partial:
        audit.check(all(r['energy'] for r in (rows[0],rows[200],rows[201],rows[-1])),
                    'Missing step endpoint energies')
        expected = 1202 if (root/'reference/matched_energy.csv').exists() else 402
        audit.check(sum(bool(r['energy']) for r in rows)==len(hist)==expected,'History mismatch')
        audit.check(all(('ALLFD' in rec and 'ALLKE' in rec and 'ETOTAL' in rec) for rec in hist.values()),
                    'Missing energy component')
        index = json.loads((out/'index.json').read_text())
        audit.check(len(index['groups'])==45 and len(index['frames'])==1202,'Incomplete checks')
    export_curves(rows,dest.with_suffix('.csv'))
    payload = dict(frames=rows,maps=maps(rows,out,root),complete=not partial,
                   nodes=audit.NODE[-1],cells=audit.CELL[-1],quick=audit.NODE[-1]==1906)
    html = Path(__file__).with_name('p46j_view.html').read_text(encoding='utf8')
    audit.check(html.count('__P46J_DATA__')==1,'Missing report placeholder')
    text = html.replace('__P46J_DATA__',json.dumps(payload,separators=(',',':'),allow_nan=False))
    tmp = dest.with_suffix('.tmp')
    tmp.write_text(text,encoding='utf8')
    tmp.replace(dest)
    print('Frames',len(rows),'duration',rows[-1]['t'],'size',len(text))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('target',type=Path)
    parser.add_argument('--prefix',default='pair')
    parser.add_argument('--partial',action='store_true')
    args = parser.parse_args()
    build(args.root,args.prefix,args.target,args.partial)
