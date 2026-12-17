"""Run after p37_matrix.py. Pass the S4R verification executable as argument."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(exe, folder, deck, sign):
    # 对称剪伸没有钻转。反对称剪切在转角受限时必须产生反力矩。
    speed = next(s.split(',')[-1] for s in deck.splitlines() if s.startswith('SHEAR00TOP, 1, 1,'))
    deck = deck.replace('SHEAR00ALLN, 2, 6', 'SHEAR00ALLN, 3, 6\nSHEAR00LEFT, 2, 2')
    deck = deck.replace('*OUTPUT, FIELD', f'SHEAR00RIGHT, 2, 2, {sign*float(speed)}\n*OUTPUT, FIELD')
    inp = folder / 'patch.inp'
    out = folder / 'patch.csv'
    inp.write_text(deck)
    subprocess.run([exe, inp, out], check=True, stdout=subprocess.DEVNULL)
    with out.open() as src:
        rows = [r for r in csv.DictReader(src) if r['kind'] == 'NODE']
    assert len(rows) == 4
    total = 0.
    for row in rows:
        i = int(row['label']) - 1
        x = 10*(i%2) + float(row['U1'])
        y = 10*(i//2) + float(row['U2'])
        m = float(row['IM3'])
        total += x*float(row['IF2']) - y*float(row['IF1']) + m
        assert abs(m) < 1.e-8 if sign == 1 else abs(m) > 1.
    assert abs(total) < 1.e-7, total
    print('PASS', sign, 'net moment', total)


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        for sign in (1, -1):
            check(Path(sys.argv[1]).resolve(), Path(tmp), Path('shear00.inp').read_text(), sign)
