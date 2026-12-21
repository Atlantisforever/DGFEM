"""Check S4R strain measures against the actual final affine map of each patch."""
import csv
import math
from pathlib import Path
import sys


def exact(group, u):
    if group != 'shear':
        axial = math.log1p(u / 10.)
        return (axial, 0., 0.), (axial, 0., 0.)
    # Simple shear F = [[1,g],[0,1]]. Return engineering shear in slot 3.
    g = u / 10.
    a = math.atan(g/2.)
    h = math.asinh(g/2.)
    log = (h*math.sin(a), -h*math.sin(a), 2.*h*math.cos(a))
    # Integral of R^T D R in the polar frame, rotated back to the spatial frame.
    x = -math.log1p(g*g/4.)
    y = 2.*a - .5*g
    normal = math.cos(2.*a)*x + math.sin(2.*a)*y
    shear = -math.sin(2.*a)*x + math.cos(2.*a)*y
    return log, (normal,-normal,2.*shear)


def check(folder, verify=True):
    for group in ('pull','squeeze','cycle','shear'):
        peak = [0.,0.]
        for n in range(20):
            with (folder / f'{group}{n:02d}.csv').open() as stream:
                rows = list(csv.DictReader(stream))
            u = next(float(r['U1']) for r in rows if r['kind']=='NODE' and r['label']=='4')
            target = exact(group,u)
            points = [r for r in rows if r['kind']=='ELEMENT']
            assert sorted(int(r['section_point']) for r in points)==[1,2,3,4,5]
            for r in points:
                for i,field in enumerate(('LE','RATE_INT')):
                    for c,value in zip(('11','22','12'),target[i]):
                        err = abs(float(r[field+c])-value)
                        assert math.isfinite(err)
                        peak[i] = max(peak[i],err)
        print(folder,group,'max absolute LE and RATE_INT errors',*peak)
        assert peak[0] < 1.e-11
        if verify:
            assert peak[1] < 1.e-6


if __name__ == '__main__':
    # The first argument is the current run. Optional additional runs are baselines.
    for i,path in enumerate(sys.argv[1:] or ['.']):
        check(Path(path), verify=i == 0)
