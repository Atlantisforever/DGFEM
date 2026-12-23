"""P46 H: INP -> production solver -> VTK -> independently extracted Abaqus fields."""
import argparse
import csv
import json
import math
import tempfile
from collections import defaultdict
from pathlib import Path

import p46h
from p46e_vtk import solve


ROOT = Path(__file__).parent
TOL = 1.e-6  # relative, 1.e-4 percent


def close(x, y, tol=2.e-11):
    assert math.isclose(x, y, rel_tol=tol, abs_tol=1.e-13), (x, y)


def fields(frame, full):
    """One RP on the disk and on the engineering model; never use a rigid EDT."""
    f = frame
    scales = [x for x in f['EMSF_INC'] if x > 0.]
    assert min(scales) >= 1.
    if 'EMSF_VALID' in f:
        assert f['EMSF_VALID'] == f['EDT_VALID'] == f['EMSF_INC_VALID']
        assert sum(f['EMSF_VALID']) == len(scales)
    ret = dict(time=f['StepTime'][0], n=len(scales), minScale=min(scales), maxScale=max(scales),
               edt=min(x for x in f['EDT_INC'] if x > 0.), Tmax=max(f['NT11']),
               pressure=max(f.get('CPRESS',[0.])), DMASS=f['DMASS'][0], ALLKE=f['ALLKE'][0],
               ALLFD=f.get('CFRICWORK',[0.])[0], ALLMW=f['MS_WORK'][0],
               dt=f['DT'][0], mech=f['DT_MECH'][0], contact=f['DT_CONTACT'][0],
               thermal=f['DT_THERMAL'][0], added=f['MASS_ADDED'][0], updates=f['MS_UPDATES'][0])
    if 'RigidReference' in f:
        rp = f['RigidReference'].index(1)
        axis = 1 if full else 2
        ret.update(RF=f['RF'][rp][axis], RM=f['RM'][rp][axis])
    if full:
        # Plate nodes carry mechanical mass. Rigid contact forces return to the RP.
        assert sum(f['MASS_VALID'])==61812
        ret['plate'] = max(p for p,ok in zip(f['CPRESS'],f['MASS_VALID']) if ok)
        ret['tool'] = max(p for p,ok in zip(f['CPRESS'],f['MASS_VALID']) if not ok)
    return ret


def reference():
    rows = defaultdict(list)
    with (ROOT/'p46h_reference.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            job = row.pop('job')
            rows[job].append({k:float(v) for k,v in row.items() if v})
    assert len(rows) == 58
    return rows


def compare(exe, q, job, rows):
    src = (q/(job+'.inp')).read_text()
    full = job == 'FSW_H'
    # Only add diagnostic variables. No changes to loads, contact, timing or material.
    src = src.replace('RF,NT','RF,RM,NT').replace('RF, RFL, U, V','RF, RM, RFL, U, V, QFRIC, QFILM, MASS')
    src = src.replace('NT,RFL','NT,RFL,MASS')
    # A requested time mark can fall one increment later in the ODB.
    if not full and max(r['inc'] for r in rows)<=100:
        src = src.replace('field,number interval=10','field,frequency=1')
    frames = solve(exe,job,src)
    by_inc = {(i,int(f['Increment'][0])):f for (i,_),f in frames.items()}
    assert len(frames)==len(by_inc)
    out = []
    for row in rows:
        i, n = int(row['step']), int(row['inc'])
        f = by_inc[i,n]
        data = fields(f,full)
        assert data['n']==row['n']
        close(data['time'],row['time'],1.e-7)
        out.append(dict(step=i,inc=n,ref=row,dg=data))
    for step in {k[0] for k in by_inc}:
        last = max(n for i,n in by_inc if i==step)
        assert any(r['step']==step and r['inc']==last for r in rows)
    if full:
        assert len(frames)==3 and last==20 and len(f['xyz'])==74235 and data['n']==50000
        assert data['updates']==21 and data['contact']>0. and data['thermal']>0.
        assert frames[1,0]['CFRICWORK']==[0.] and out[0]['dg']['pressure']>0.
        close(data['dt'],1.e-4)
        close(data['mech'],.00025)
        assert 0.<sum(f['QFRIC'])*data['dt']<=data['ALLFD']-by_inc[1,10]['CFRICWORK'][0]
        assert data['ALLFD']==f['CFRICHEAT'][0] and data['ALLFD']>0.
    if job=='h48':
        assert frames[1,25]['EMSF_INC']==frames[1,24]['EMSF']
        assert frames[1,25]['EMSF'][0]<frames[1,25]['EMSF_INC'][0]
        close(f['ALLKE'][0]-frames[1,0]['ALLKE'][0], f['MS_WORK'][0])
    if job in ('h52','h55','h57'):
        assert data['updates']=={'h52':501,'h55':5001,'h57':101}[job]
    if job=='h03':
        # The single-element estimate is capped by conduction/convection.
        # Multiple exposed faces also limit the assembled thermal step.
        assert data['thermal'] < data['edt'] < data['mech']
    errors = {}
    for key in ('minScale','maxScale','edt','Tmax','pressure','plate','tool','RF','RM','DMASS','ALLKE','ALLMW','ALLFD'):
        pairs = [(r['ref'][key],r['dg'][key]) for r in out if key in r['ref']]
        if not pairs:
            continue
        peak = max(abs(x) for x,y in pairs)
        delta = max(abs(x-y) for x,y in pairs)
        errors[key] = [delta,100.*delta/peak if peak>1.e-12 else None]
    return dict(frames=len(frames),data=out,errors=errors)


def verify(report):
    # Report every mismatch, including checks outside the H mass scaling module.
    issues = {}
    for name, result in report['jobs'].items():
        for key, (delta, pct) in result['errors'].items():
            if delta>1.e-10 and (pct is None or pct>100.*TOL):
                issues.setdefault(name,[]).append(key)
    print('Exceptions for sampled scalar metrics',issues)
    report['issues'] = issues


def film_limits(exe,q):
    """Supplemental Abaqus 2026 double=both probes, final EDT in seconds."""
    brick = (q/'h03.inp').read_text().replace('length=0.01','length=0.1')
    brick = brick.replace('1.e-7,1.e-5','1.e-7,1.e-6')
    for side in range(2,7):
        brick = brick.replace('SOLID,S%d\n'%side,'')
    tet = (q/'h19.inp').read_text().replace('nodes=10000','nodes=5')
    skew = (q/'h45.inp').read_text().replace('nodes=10000','nodes=5')
    hot = 'Conductivity\n1000.,'
    probes = [
        (brick,0.028532765805721283),
        (brick.replace('SOLID,S1','SOLID,S1\nSOLID,S2'),0.028532765805721283),
        (brick.replace('0.01,','0.02,'),0.040371667593717575),
        (brick.replace(',0.01',',0.02'),0.05711441859602928),
        (brick.replace('0.01,0.01,','0.013,0.01,'),0.029668645933270454),
        (brick.replace('*Variable','*Bulk Viscosity\n0.,0.\n*Variable'),0.028532765805721283),
        (brick.replace('100000.','0.05').replace('Conductivity\n1.,',hot),0.016666661947965622),
        (tet,0.014242000877857208),
        (skew,0.012667117640376091),
        (tet.replace('100000.','0.1').replace('Conductivity\n1.,',hot),0.0041666654869914055),
    ]
    peak = 0.
    for i,(src,ref) in enumerate(probes):
        frames = solve(exe,'film%d'%i,src)
        dt = frames[max(frames)]['EDT_INC'][0]
        close(dt,ref,TOL)
        peak = max(peak,abs(dt/ref-1.))
    print('Supplemental EDT checks',len(probes),'max percent',100.*peak)


def diagnostics(exe, q):
    raw = (q/'h01.inp').read_text().replace('NT,RFL','NT,RFL,MASS')
    bare = (q/'h04.inp').read_text().replace('NT,RFL','NT,RFL,MASS')
    a = solve(exe,'scaled',raw)
    b = solve(exe,'plain',bare)
    assert all(a[k]['NT11']==b[k]['NT11'] and a[k]['DT_THERMAL']==b[k]['DT_THERMAL'] for k in a)
    sf = a[1,0]['EMSF'][0]
    dt = b[1,0]['EDT_RAW'][0]
    close(sf,(.00025/dt)**2)
    close(a[1,10]['MASS_ADDED'][0],.001*(sf-1.))
    assert a[1,10]['MS_UPDATES']==[5.] and b[1,10]['MS_UPDATES']==[0.]
    assert a[1,10]['MASS']==a[1,0]['MASS']
    # Two bricks sharing four nodes. Local scaling must not multiply the other half.
    mesh = raw.replace('*Element,type=C3D8RT', '9,.02,0.,0.\n10,.02,.01,0.\n'
                       '11,.02,0.,.01\n12,.02,.01,.01\n*Element,type=C3D8RT')
    mesh = mesh.replace('*Solid Section','2,2,9,10,3,6,11,12,7\n*Elset,elset=LHS\n1,\n'
                        '*Elset,elset=RHS\n2,\n*Solid Section').replace('type=ROLLING','elset=LHS,type=ROLLING')
    rhs = '*Variable Mass Scaling,elset=RHS,dt=.0002,frequency=5\n'
    for extra, right in [('',1.),(rhs,(.0002/dt)**2)]:
        f = solve(exe,'region',mesh.replace('*Sfilm',extra+'*Sfilm'))[1,10]
        close(f['EMSF'][1],right)
        close(f['MASS'][0],.000125*sf)
        close(f['MASS'][1],.000125*(sf+right))
        close(f['MASS'][-1],.000125*right)
        close(f['DMASS'][0],50.*(sf+right-2.))
        assert f['MS_UPDATES']==([21.] if extra else [5.])
    region = mesh.replace('*Element Output','*Element Output,elset=LHS')
    assert solve(exe,'masked',region)[1,0]['EMSF_VALID']==[1.,0.]
    step = bare[bare.index('*Step'):].replace('COOL1','COOL2')
    for mode,count in [('',5),('*Variable Mass Scaling\n',0)]:
        f = solve(exe,'carry',raw+step.replace('*Sfilm',mode+'*Sfilm'))
        assert f[2,10]['MS_UPDATES']==[count]
        assert f[1,10]['MASS']==f[2,0]['MASS']==f[2,10]['MASS']
        assert f[1,10]['NT11']==f[2,0]['NT11']
    auto = raw.replace(',Direct User Control','').replace('1.e-7,1.e-5',',.001')
    frames = solve(exe,'automatic',auto)
    end = frames[max(frames)]
    assert end['StepTime']==[.001] and 0.<end['DT'][0]<=end['DT_MECH'][0]
    # Three mass levels under identical prescribed contact motion.
    disk = (q/'h20.inp').read_text().replace('RF,NT','RF,RM,NT')
    block = disk[disk.index('*Variable'):disk.index('*Contact Pair')]
    study = []
    for count in (0,1000000,10000):
        rule = block.replace('10000,','%d,'%count) if count else ''
        f = solve(exe,'disk',disk.replace(block,rule))[1,10]
        study.append(fields(f,False))
    assert study[0]['maxScale']==1.<study[1]['maxScale']<study[2]['maxScale']
    assert study[0]['contact']<study[1]['contact']<study[2]['contact']
    for row in study[1:]:
        close(row['ALLKE'],study[0]['ALLKE'])
        close(row['thermal'],study[0]['thermal'])
    assert study[0]['RF']!=study[2]['RF']
    print('Mass, shared nodes, regions, carry, automatic stepping, contact sensitivity passed')
    return study


def reject(exe,q):
    raw = (q/'h01.inp').read_text()
    bare = (q/'h04.inp').read_text()
    disk = (q/'h20.inp').read_text()
    block = raw[raw.index('*Variable'):raw.index('*Sfilm')]
    invalid = [
        (raw.replace('feed rate=0.02','feed rate=0'),'positive'),
        (raw.replace('length=0.05','length=-1.'),'positive'),
        (raw.replace('nodes=10000','nodes=0'),'positive'),
        (raw.replace('nodes=10000','nodes=1.5'),'positive'),
        (raw.replace('number interval=4','frequency=0'),'positive'),
        (raw.replace('number interval=4','frequency=3,number interval=4'),'mutually exclusive'),
        (raw.replace(',number interval=4',''),'requires FREQUENCY'),
        (raw.replace('nodes=10000','nodes=10000,cross section=9999'),'duplicate'),
        (raw.replace('type=ROLLING','type=ROLLING,foo=1'),'unsupported'),
        (raw.replace(block,block+block),'overlapping'),
        (raw.replace(block,block+'*Variable Mass Scaling\n'),'only definition'),
        (raw.replace(block,'*Variable Mass Scaling,DT=0.,frequency=1\n'),'positive'),
        (raw.replace(block,block+'1.0\n'),'no data lines'),
        (disk.replace('type=ROLLING','elset=TOOL,type=ROLLING'),'no deformable'),
        (raw.replace('type=ROLLING','elset=ABSENT,type=ROLLING'),'ABSENT'),
        (bare.replace('1.e-7,1.e-5','1.e-5,1.e-5'),'stability limit'),
        (raw.replace('20.,100000.','20.,1.e12'),'thermal='),
        (disk.replace('1000000000000.0,','1.e21,'),'contact='),
    ]
    for i,(text,fragment) in enumerate(invalid):
        try:
            solve(exe,'invalid%d'%i,text)
        except RuntimeError as e:
            assert fragment in str(e), (i,fragment,str(e)[-300:])
        else:
            raise AssertionError('invalid input accepted %d'%i)
    print(len(invalid),'invalid inputs rejected')


def check(exe,fsw=None):
    jobs = {}
    refs = reference()
    with tempfile.TemporaryDirectory() as folder:
        q = Path(folder)
        p46h.generate(q)
        study = diagnostics(exe,q)
        reject(exe,q)
        film_limits(exe,q)
        if fsw:
            p46h.engineering(q,fsw)
        for job,rows in refs.items():
            if job=='FSW_H' and not fsw:
                continue
            jobs[job] = compare(exe,q,job,rows)
    print('jobs',len(jobs),'VTK',sum(v['frames'] for v in jobs.values()),
          'ODB',sum(len(v['data']) for v in jobs.values()))
    for k in ('minScale','maxScale','edt','Tmax','pressure','RF','RM','DMASS','ALLKE','ALLMW','ALLFD'):
        err = [(v['errors'][k][1],name) for name,v in jobs.items()
               if name!='FSW_H' and k in v['errors'] and v['errors'][k][1] is not None]
        print(k,sorted(err,reverse=True)[:4])
    if fsw:
        print('FSW',jobs['FSW_H']['data'][-1])
    return dict(jobs=jobs,study=study)


def export(report, output=None, html=None):
    raw = json.dumps(report,allow_nan=False,separators=(',',':'))
    if output:
        output.write_text(raw,encoding='utf8')
    if html:
        src = (ROOT/'P46H.htm').read_text(encoding='utf8')
        a = src.index('\n',src.index('<script id="result"'))+1
        b = src.index('</script>',a)
        html.write_text(src[:a]+raw.replace('</','<\\/')+'\n'+src[b:],encoding='utf8')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('fsw',type=Path,nargs='?')
    parser.add_argument('output',type=Path,nargs='?')
    parser.add_argument('--html',type=Path)
    parser.add_argument('--strict',action='store_true',help='Require precision also on the engineering short run.')
    args = parser.parse_args()
    report = check(args.exe.resolve(),args.fsw)
    verify(report)
    export(report,args.output,args.html)
    if any(args.strict or name!='FSW_H' for name in report['issues']):
        raise SystemExit('Precision NOT accepted. See exceptions listed above.')
