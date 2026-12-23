"""Full 12 mm S4R compression. Only the contact discretization changes between runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import partial
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

from check_contact import check, check_onset


def compare(rows, path):
    with path.open(encoding='utf-8-sig') as stream:
        ref = list(csv.DictReader(stream))
    assert len(ref) == len(rows) == 41
    times = [abs(r['time_s']-float(b['time_s'])) for r, b in zip(rows, ref)]
    assert max(times) < 1.e-6 and all(r['frame']==int(b['frame']) for r, b in zip(rows, ref))
    table = [f'max frame time offset {max(times):.5g} s',
             'field                        end DGFEM    end Abaqus     end %    max/peak %   frame']
    for key in ('lower_min_U3_mm', 'upper_min_U3_mm', 'upper_CFN3_N', 'upper_peak_CPRESS_MPa',
                'lower_max_PEEQ', 'upper_max_PEEQ'):
        values = [float(b[key]) for b in ref]
        errors = [abs(r[key]-v) for r, v in zip(rows, values)]
        peak = max(map(abs, values))
        assert peak>0 and values[-1]!=0.
        table.append(f'{key:25} {rows[-1][key]:12.7g} {values[-1]:12.7g} '
                     f'{100*errors[-1]/abs(values[-1]):9.4f} {100*max(errors)/peak:12.4f} '
                     f'{errors.index(max(errors)):6d}')
    return '\n'.join(table)


def run(method, binary, ref):
    source = Path(__file__).with_name('s4r_hemisphere_plate_contact.inp')
    deck = source.read_text(encoding='ascii')
    assert deck.count('*CONTACT PAIR,') == 1
    if method!='NODE TO SURFACE':
        deck = deck.replace('*CONTACT PAIR,', '*CONTACT PAIR, TYPE='+method+',')
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        exe = root / 'DGFEM.exe'
        shutil.copyfile(binary, exe)
        inp = root / source.name
        inp.write_text(deck, encoding='ascii')
        proc = subprocess.run([exe, inp, '-vtk'], cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(method+' '+proc.stdout.decode(errors='replace')[-900:])
        assert len(list(root.glob('*_step1_*.vtk')))==41, method
        rows = check(root, root/'history.csv', onset=None)
        for row in rows:
            assert all(math.isfinite(v) for v in row.values()), (method, row)
        header = (f'{method} 41 frames, max normal force {max(r["upper_CFN3_N"] for r in rows):.9g} N, '
                  f'max pressure {max(r["upper_peak_CPRESS_MPa"] for r in rows):.9g} MPa')
        start = [(r['frame'], r['lower_min_U3_mm'], r['upper_min_U3_mm'], r['upper_CFN3_N'])
                 for r in rows[9:13]]
        print(header+'\nonset samples '+str(start)+('\n'+compare(rows,ref) if ref else ''), flush=True)
        # The coarse Mortar basis tests the weighted gap over the full support of each node.
        check_onset(rows, 11 if method=='MORTAR' else 10)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('binary', type=Path)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--method', action='append', choices=['NODE TO SURFACE','SURFACE TO SURFACE','MORTAR'])
    args = parser.parse_args()
    tests = args.method or ['NODE TO SURFACE','SURFACE TO SURFACE','MORTAR']
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(partial(run, binary=args.binary.resolve(), ref=args.reference), tests))
