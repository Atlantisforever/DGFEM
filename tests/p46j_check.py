"""P46 J: verify topology and match every VTK frame to the ODB from the same mesh."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import time

import numpy as np
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.util.numpy_support import vtk_to_numpy


SOURCE = 'B559A0492B0B5CD93D7D3424939D8A24179AD0B2202B7FE22D4C1C0B8DD459A7'
NAMES = ('PLATE1-1', 'PLATE2-1', 'TOOL-1')
NODE = (0,30906,61812,74235)
CELL = (0,25000,50000,113634)
FREQ = (50,70)
COUNTS = (201,1001)
DT = .0001


def configure(root):
    """Derive instance offsets from this job only. Reject unrelated mesh layouts."""
    global NODE, CELL
    with np.load(root/'reference/mesh.npz') as mesh:
        nodes = tuple(len(mesh['n%d'%i]) for i in range(3))
        cells = tuple(len(mesh['e%d'%i]) for i in range(3))
    check((nodes,cells) in (((30906,30906,12423),(25000,25000,63634)),
                            ((861,861,184),(480,480,528))), 'Unexpected FSW mesh')
    NODE = tuple(map(int,np.cumsum((0,)+nodes)))
    CELL = tuple(map(int,np.cumsum((0,)+cells)))


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def prepare(src, root):
    """Only a DGFEM contact formulation selector is added. No resampling or load edits."""
    base = src.read_bytes()
    check(hashlib.sha256(base).hexdigest().upper()==SOURCE, 'Review input and sampling for this model')
    token = b'*Contact Pair,'
    opt = token+b'DGFEM FORMULATION=EXPLICIT PAIR,'
    data = base.replace(token,opt)
    check(data.count(opt)==4 and data.replace(opt,token)==base, 'Contact pair definition')
    root.mkdir(parents=True,exist_ok=True)
    for name, text in [('FSW_J.inp',base), ('pair.inp',data)]:
        file = root/name
        if file.exists():
            check(file.read_bytes()==text, 'Existing deck changed: '+name)
        else:
            file.write_bytes(text)


def read_frame(path):
    r = vtkUnstructuredGridReader()
    r.SetFileName(str(path))
    r.ReadAllScalarsOn()
    r.ReadAllVectorsOn()
    r.ReadAllTensorsOn()
    r.ReadAllFieldsOn()
    r.Update()
    g = r.GetOutput()
    check(not r.GetErrorCode() and g.GetNumberOfPoints()==NODE[-1] and
          g.GetNumberOfCells()==CELL[-1], str(path))
    arrays = {'xyz':vtk_to_numpy(g.GetPoints().GetData()),
              'conn':vtk_to_numpy(g.GetCells().GetConnectivityArray()),
              'offset':vtk_to_numpy(g.GetCells().GetOffsetsArray())}
    for attrs,n in [(g.GetFieldData(),1),(g.GetPointData(),NODE[-1]),(g.GetCellData(),CELL[-1])]:
        for i in range(attrs.GetNumberOfArrays()):
            arr = attrs.GetArray(i)
            k = arr.GetName()
            check(arr.GetNumberOfTuples()==n and k not in arrays,k)
            arrays[k] = vtk_to_numpy(arr)
    check(all(np.isfinite(v).all() for v in arrays.values()), 'Non-finite VTK data')
    return arrays


def mesh_data(root, prefix):
    initial = read_frame(root/(prefix+'_initial.vtk'))
    check('TimeValue' not in initial, 'Expected initial mesh')
    mesh = np.load(root/'reference/mesh.npz')
    labels = []
    x = initial['xyz']
    conn = initial['conn']
    off = initial['offset']
    for i in range(3):
        n, e = NODE[i], CELL[i]
        ids = mesh['n%d'%i]
        elems = mesh['e%d'%i]
        labels.extend(ids)
        check(np.array_equal(ids, np.arange(1,NODE[i+1]-n+1)), 'Node order '+NAMES[i])
        check(np.array_equal(elems, np.arange(1,CELL[i+1]-e+1)), 'Element order '+NAMES[i])
        check(np.max(abs(x[n:NODE[i+1]]-mesh['x%d'%i])) < 5.e-9, 'Initial placement '+NAMES[i])
        c = mesh['c%d'%i]
        check(np.all(np.diff(off[e:CELL[i+1]+1])==c.shape[1]) and
              np.array_equal(conn[off[e]:off[CELL[i+1]]]-n+1,c.ravel()), 'Connectivity '+NAMES[i])
    initial['labels'] = np.asarray(labels)
    initial['surf'] = surface(x)
    initial['mass'] = physical_mass(x,conn)
    return initial


def surface(x):
    # Two top faces are distinct even where the plates meet. Keep the duplicate seam nodes.
    top = []
    for start,end in zip(NODE[:2],NODE[1:3]):
        idx = np.flatnonzero(abs(x[start:end,1])<1.e-8)+start
        z = np.round(x[idx,2],8)
        nz = len(np.unique(z))
        face = idx[np.lexsort((x[idx,0],-z))].reshape(nz,-1)
        check(np.all(np.diff(x[face,0],axis=1)>0.) and np.all(np.diff(x[face,2],axis=0)<0.),
              'Unstructured top surface')
        check(np.ptp(x[face,0],axis=0).max()<1.e-8 and np.ptp(x[face,2],axis=1).max()<1.e-8,
              'Top surface is not rectangular')
        top.append(face)
    return np.column_stack(top)


def physical_mass(x,conn):
    # Independent enthalpy estimate. Original plates are rectangular bricks, tool is linear tetrahedra.
    mass = np.zeros(len(x))
    for i,n,rho in ((0,8,2700.),(1,4,7800.)):
        start = CELL[2]*8
        c = conn[:start].reshape(-1,n) if i==0 else conn[start:].reshape(-1,n)
        v = x[c[:,[1,3,4] if i==0 else [1,2,3]]]-x[c[:,0],None]
        vol = np.linalg.det(v)/(1. if i==0 else 6.)
        check(np.min(vol)>0., 'Invalid reference volume')
        np.add.at(mass,c,(rho/n)*vol[:,None])
    return mass


def enthalpy(nt,mass):
    # Integral of the plate input's tabulated specific heat, relative to the initial 20 degrees.
    t = nt[:NODE[2]]
    h = 910.*(t-20.)
    knots = [(25,910),(50,930),(100,940),(150,970),(200,990),(250,1000),(300,1010),(350,1060)]
    for (a,ca),(b,cb) in zip(knots,knots[1:]):
        h += (.5*(cb-ca)/(b-a))*np.clip(t-a,0.,b-a)**2 + (cb-ca)*np.maximum(t-b,0.)
    v = np.sum(h*mass[:NODE[2]])+460.*np.sum((nt[NODE[2]:-1]-20.)*mass[NODE[2]:-1])
    return float(v)


def mises(s):
    return np.sqrt(.5*((s[:,0]-s[:,1])**2+(s[:,1]-s[:,2])**2+(s[:,2]-s[:,0])**2)+
                   3.*np.sum(s[:,3:]**2,axis=1))


def rotation(mesh,a):
    # Fit the tool rotation from ODB nodal displacements. No temperature or DGFEM values enter R.
    x = mesh['xyz'][NODE[2]:-1]-mesh['xyz'][-1]
    y = x+a['U'][NODE[2]:-1]-a['U'][-1]
    u,_,v = np.linalg.svd(x.T@y)
    r = u@v
    check(np.linalg.det(r)>0 and np.max(abs(x@r-y))<2.e-8, 'Tool is not a rigid rotation')
    return r


def pair_frame(ref, vtk, mesh, step, j):
    a = {k:ref[k].astype(float) for k in ref.files}
    d = vtk
    inc = int(a['inc'])
    t = inc*DT
    t0 = 0. if step==1 else 1.
    check(inc==d['Increment'][0] and step==d['Step'][0] and j==d['StepFrame'][0] and
          d['Frame'][0]==j+(step-1)*COUNTS[0] and abs(t-float(a['t']))<=5.e-7 and
          abs(d['StepTime'][0]-t)<1.e-11 and abs(d['TimeValue'][0]-t0-t)<1.e-11,
          'Mismatched times or increments at %d/%d' % (step,j))
    check(np.array_equal(mesh['labels'],d['ExternalNodeId']) and
          np.array_equal(d['ModelNodeId'],np.arange(1,NODE[-1]+1)) and
          np.array_equal(mesh['conn'],d['conn']) and np.array_equal(mesh['offset'],d['offset']),
          'Changed model mapping')
    check(np.array_equal(np.flatnonzero(d['RigidReference']),[NODE[-1]-1]) and
          np.array_equal(np.flatnonzero(d['NT11_VALID']),np.arange(NODE[-1]-1)) and
          np.array_equal(np.flatnonzero(d['S_VALID']),np.arange(CELL[2])) and
          np.array_equal(np.flatnonzero(d['PEEQ_VALID']),np.arange(CELL[2])), 'Field masks')
    check(np.max(abs(mesh['xyz']+d['U']-d['xyz']))<1.e-11,'Deformed position')
    result = dict(step=step,frame=j,inc=inc,t=t0+t,metrics={},hot={},energy={})

    def record(key,x,y,ids=None):
        # Every field sample enters the infinity norm, including locations away from the hotspot.
        x,y = np.atleast_1d(x),np.atleast_1d(y)
        check(x.shape==y.shape and x.size>0,key)
        delta = np.abs(x-y)
        ix = np.unravel_index(delta.argmax(),x.shape)
        index = int(ids[ix[0]]) if ids is not None else int(ix[0])+1
        result['metrics'][key] = [float(x.ravel()[abs(x).argmax()]),float(y.ravel()[abs(y).argmax()]),
                                  float(delta[ix]),index,int(ix[-1])+1 if x.ndim==2 else 1,
                                  float(x[ix]),float(y[ix])]
    for key,axis in [('U',1),('U',2),('VR',1),('RF',1),('RF',2),('RM',1)]:
        x = a[key] if key in ('VR','RM') else a[key][-1]
        record('RP.'+key+str(axis+1),x[axis],d[key][-1,axis],[mesh['labels'][-1]])

    # Double precision common spatial basis. ODB rigid-tool HFL is expressed in its reference axes.
    a['HFL'][CELL[2]:] = a['HFL'][CELL[2]:] @ rotation(mesh,a)
    a['NT11'] = a['NT11'].ravel()
    a['TEMP'] = a['TEMP'].ravel()
    a['PEEQ'] = a['PEEQ'].ravel()
    a['RFL'] = a['RFL11'].ravel()
    a['MISES'] = mises(a['S'])
    d['S'] = d['S'][:,[0,4,8,1,2,5]]
    d['MISES'] = d['S_MISES']
    for i,name in enumerate(NAMES):
        nn = slice(NODE[i],NODE[i+1]-(i==2))
        cc = slice(CELL[i],CELL[i+1])
        for key in ('NT11','RFL','U'):
            record(name+'.'+key,a[key][nn],d[key][nn])
        for key in (('TEMP','HFL','S','MISES','PEEQ') if i<2 else ('TEMP','HFL')):
            record(name+'.'+key,a[key][cc],d[key][cc])
        for num,fields in enumerate((a,d)):
            pos = int(np.argmax(fields['NT11'][nn]))+nn.start
            result['hot'][name+str(num)] = [pos-nn.start+1,float(fields['NT11'][pos]),
                                           *(mesh['xyz'][pos]+fields['U'][pos]).tolist()]
    for p in range(1,5):
        actual = []
        for i in ((p-1)%2,2):
            labels,pr,sh = a['p%d_%d'%(p,i)].T
            ids = labels.astype(int)-1+NODE[i]
            actual.extend(ids)
            tag = 'C%d.%s.'%(p,NAMES[i])
            record(tag+'CPRESS',pr,d['CPRESS_PAIR_%d'%p][ids],labels)
            record(tag+'CSHEAR',sh,np.linalg.norm(d['CSHEAR_PAIR_%d'%p][ids],axis=1),labels)
        check(np.array_equal(np.sort(actual),np.flatnonzero(d['CSTRESS_VALID_PAIR_%d'%p])),
              'Contact domain changed')
    for key in ('ALLKE','CFRICWORK','CFRICHEAT','CFRICADJ','MS_WORK','DMASS',
                'DT_MECH','DT_CONTACT','DT_THERMAL'):
        result['energy'][key] = float(d[key][0])
    for k,fields in [('odb',a),('vtk',d)]:
        result['energy'][k+'_enthalpy'] = enthalpy(fields['NT11'],mesh['mass'])
    top = mesh['surf']
    contour = np.stack((a['NT11'][top], d['NT11'][top]))
    return result,contour

def load_energy(root,original=False):
    energy = {}
    path = root/'reference/matched_energy.csv'
    if original or not path.exists():
        path = root/'reference/energy.csv'
    with path.open() as stream:
        for row in csv.DictReader(stream):
            t = float(row['t'])
            inc = round(t/DT)
            check(abs(t-inc*DT)<5.e-7, 'History time')
            item = energy.setdefault((int(row['step']),inc),{})
            check(row['name'] not in item, 'Duplicate energy record')
            item[row['name']] = float(row['value'])
    return energy


def combine(root, out, frames):
    hist = load_energy(root)
    groups = {}
    for row in frames:
        record = hist.get((row['step'],row['inc']))
        if record:
            row['energy'].update(record)
            for b,k in (('ALLKE','ALLKE'),('ALLFD','CFRICWORK')):
                x, y = record[b], row['solver'][k]
                row['metrics']['MODEL.'+b] = [x,y,abs(x-y),0,0,x,y]
        for k,values in row['metrics'].items():
            old = groups.setdefault(k,dict(peak=0.,diff=-1.,count=0))
            old['count'] += 1
            old['peak'] = max(old['peak'], abs(values[0]))
            if values[2]>old['diff']:
                old.update(diff=values[2],step=row['step'],inc=row['inc'],time=row['t'],
                           label=values[3],component=values[4],abaqus=values[5],dgfem=values[6])
    for r in groups.values():
        r['error_pct'] = 100*r['diff']/r['peak'] if r['peak'] else None
        r['passed'] = r['diff']<=max(1.e-10,1.e-6*r['peak'])
    with (out/'checks.csv').open('w',newline='') as fp:
        wr = csv.DictWriter(fp,fieldnames=['metric',*next(iter(groups.values()))])
        wr.writeheader()
        for k,r in groups.items():
            wr.writerow(dict(metric=k,**r))
    (out/'index.json').write_text(json.dumps(dict(groups=groups,frames=frames),allow_nan=False,
                                            separators=(',',':')),encoding='ascii')
    passed = sum(r['passed'] for r in groups.values())
    print(f'{len(frames)}/{sum(COUNTS)} frames, {passed}/{len(groups)} checks within tolerance',
          flush=True)
    return passed==len(groups)


def evaluate(root,prefix,partial,follow):
    configure(root)
    out = root/(prefix+'_checks')
    out.mkdir(exist_ok=True)
    mesh = mesh_data(root,prefix)
    frames = []
    last = None
    for step,count in enumerate(COUNTS,1):
        for j in range(count):
            tag = 's%d_%04d'%(step,j)
            ref = root/'reference'/(tag+'.npz')
            vtk = root/f'{prefix}_step{step}_{j}.vtk'
            cache = out/(tag+'.json')
            pic = out/(tag+'.npy')
            if follow:
                # Never read a VTK file while the solver is still writing it.
                done = root/(prefix+'.done')
                nextvtk = root/(f'{prefix}_step{step}_{j+1}.vtk' if j+1<count else
                                f'{prefix}_step{step+1}_0.vtk')
                while not (ref.exists() and vtk.exists() and nextvtk.exists()):
                    if done.exists():
                        break
                    time.sleep(10)
            if not (vtk.exists() and ref.exists()):
                if not partial:
                    raise ValueError('Missing pair '+tag)
                return combine(root,out,frames)
            signature = [path.stat().st_mtime_ns for path in (ref,vtk,Path(__file__))]
            if cache.exists() and pic.exists():
                saved = json.loads(cache.read_text())
                if saved.get('stamp')==signature:
                    frames.append(saved)
                    continue
            d = read_frame(vtk)
            with np.load(ref) as archive:
                row,top = pair_frame(archive,d,mesh,step,j)
            row['solver'] = row.pop('energy')
            row['energy'] = {}
            row['stamp'] = signature
            if (step,j)==(2,0):
                if last is None:
                    last = read_frame(root/f'{prefix}_step1_200.vtk')
                for k in ('U','NT11','PEEQ','xyz','HFL','TEMP','CFRICWORK'):
                    check(np.allclose(last[k],d[k],atol=1.e-11,rtol=1.e-12), 'Step continuity '+k)
            last = d if (step,j)==(1,200) else None
            np.save(pic,top)
            cache.write_text(json.dumps(row,allow_nan=False),encoding='ascii')
            frames.append(row)
            if j%20==0:
                print(step,j,row['t'],row['metrics']['RP.RF2'][:2],flush=True)
    check(all(len([r for r in frames if r['step']==s])==n for s,n in enumerate(COUNTS,1)),
          'Incomplete run')
    check(len(list(root.glob(prefix+'_step*.vtk')))==sum(COUNTS),'Extra VTK frames')
    return combine(root,out,frames)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--prepare',type=Path,metavar='FSW.inp')
    p.add_argument('--prefix',default='pair')
    p.add_argument('--partial',action='store_true')
    p.add_argument('--follow',action='store_true')
    p.add_argument('--strict',action='store_true')
    args = p.parse_args()
    if args.prepare:
        prepare(args.prepare,args.root)
        return
    check(not (args.partial and args.strict),'Strict validation requires both complete steps')
    passed = evaluate(args.root,args.prefix,args.partial,args.follow)
    if args.strict and not passed:
        raise SystemExit(1)


if __name__=='__main__':
    main()
