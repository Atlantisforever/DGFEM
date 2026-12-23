"""Run with python -B tests/sysweld_check.py <DGFEM executable>."""
from math import isclose
from pathlib import Path
import subprocess
import sys
import tempfile

import p46g
import p46i


def run(folder, deck, *flags, valid=True):
    folder.mkdir()
    path = folder / 'weld.inp'
    path.write_text(deck, encoding='ascii')
    proc = subprocess.run([exe, path, *flags], cwd=folder, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    log = proc.stdout.decode('utf8', errors='replace')
    assert (proc.returncode == 0) == valid, log
    return log


def reports(log):
    return [dict(item.split('=', 1) for item in line.split()[2:])
            for line in log.splitlines() if line.startswith('[SysWeldSolver] ')]


def check_source(root):
    deck = Path(__file__).with_name('sysweld_scan.inp').read_text()
    forward, reverse = root / 'forward', root / 'reverse'
    rows = reports(run(forward, deck))
    assert len(rows) == 2 and float(rows[0]['sourceEnergy']) == 1.
    assert 'sourceEnergy' not in rows[1]
    run(reverse, deck.replace('0.,.005,.005,.01,', '.01,.005,.005,0.,'), '-sysweld')

    def values(folder, step, frame, field='NT11'):
        text = (folder / f'weld_step{step}_{frame}.vtk').read_text()
        data = text.split(f'SCALARS {field} double 1')[1].split('LOOKUP_TABLE default')[1]
        return list(map(float, data.split()[:8]))

    # rho*cp*V = 1 J/K, shared equally by eight nodes.
    for step in (1, 2):
        for frame in range(11):
            temps = values(forward, step, frame)
            back = values(reverse, step, frame)
            expected = frame/10 if step == 1 else 1.
            assert isclose(sum(temps)/8-100., expected, abs_tol=1.e-10)
            assert all(isclose(t, back[i ^ 1], rel_tol=1.e-12) for i, t in enumerate(temps))
    first = values(forward, 1, 1)
    assert first[0] > first[1]
    fixed = root / 'fixed'
    run(fixed, deck.replace('ALLN,1,3', 'ALLN,1,3\nALLN,11,11,100.'))
    assert isclose(sum(values(fixed, 1, 5, 'RFL')), -1000., abs_tol=1.e-8)
    assert isclose(sum(values(fixed, 2, 5, 'RFL')), 0., abs_tol=1.e-8)
    for i, sigma in enumerate(('0.', '1.e-6')):
        log = run(root / f'bad{i}', deck.replace('.004,', sigma+','), valid=False)
        assert 'sigma' in log, log


def check(root):
    check_source(root)
    deck = p46i.rubbing()
    base, weld = root / 'base', root / 'weld'
    assert not reports(run(base, deck))
    rows = reports(run(weld, deck, '-sysweld'))
    assert len(rows) == 2
    frames = {p.name for p in base.glob('*.vtk')}
    assert frames and frames == {p.name for p in weld.glob('*.vtk')}
    for name in frames:
        assert (base / name).read_bytes() == (weld / name).read_bytes(), name
    total = 0.
    for i, row in enumerate(rows, 1):
        heat = float(row['stepFrictionHeat'])
        assert heat > 0.
        total += heat
        vtk = (base / f'weld_step{i}_10.vtk').read_text()
        expected = float(vtk.split('CFRICHEAT 1 1 double')[1].split()[0])
        assert isclose(total, expected, rel_tol=1.e-12)
    for tet in (False, True):
        rows = reports(run(root / f'cool{tet}', p46g.cooling(tet, 2), '--sysweld', '-novtk'))
        assert len(rows) == 2
        assert float(rows[0]['peakT']) == 100. and float(rows[0]['peakTime']) == 0.
        assert 20. < float(rows[1]['peakT']) < 100.
        assert isclose(float(rows[1]['peakTime']), .001)
        assert all(float(r['stepFrictionHeat']) == 0. for r in rows)
    invalid = '*Heading\nMechanical\n*Node\n1,0.,0.,0.\n*Step,name=LOAD\n*Static\n1.,1.\n*End Step\n'
    log = run(root / 'invalid', invalid, '-sysweld', '-novtk', valid=False)
    assert 'SysWeldSolver requires' in log, log
    print(f'SysWeldSolver passed: moving heat, energy, RFL, {len(frames)} identical frames, friction, cooling, invalid inputs')


if __name__ == '__main__':
    exe = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as temp:
        check(Path(temp))
