"""Abaqus Python. Final S4R maps on the common undeformed XY footprint."""
from pathlib import Path
from odbAccess import openOdb
import numpy as np
from p37_compare import labels, read_vtk, extract


def shade(ratio):
    stops = [(18,43,99),(31,143,190),(48,192,160),(255,211,95),(195,48,45)]
    k = min(3, int(ratio*4))
    f = ratio*4-k
    return '#%02x%02x%02x' % tuple(round(a+f*(b-a)) for a,b in zip(stops[k],stops[k+1]))


def plot():
    nodes, elems = labels('fold')
    t, xyz, u, s, p, stress = read_vtk(Path('fold_step2_24.vtk'),len(nodes),len(elems))
    odb = openOdb(str(Path('../allfold.odb').resolve()),readOnly=True)
    try:
        frame = odb.steps['ELLIPSOID_FOLD'].frames[-1]
        assert abs(t-frame.frameValue)<1e-8
        ur, sr, pr, tr = extract(frame,nodes,elems)
        conn = {(part.name,e.label):e.connectivity for part in odb.rootAssembly.instances.values() for e in part.elements}
        index = {key:i for i,key in enumerate(nodes)}
        cells = np.array([[index[part,n] for n in conn[part,label]] for part,label in elems])
    finally:
        odb.close()
    xy = xyz[cells,:2]
    xy = (xy-xy.min((0,1)))*1.62
    rows = [('U magnitude (mm), nodal mean per cell',np.linalg.norm(ur,axis=1)[cells].mean(1),np.linalg.norm(u,axis=1)[cells].mean(1)),
            ('Mises (MPa), max over 5 layers',sr.max(1),s.max(1)),
            ('PEEQ, max over 5 layers',pr.max(1),p)]
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="765" viewBox="0 0 1320 765">',
           '<rect width="100%" height="100%" fill="#f5f7fa"/>',
           '<g font-family="Arial,sans-serif" fill="#152945">',
           '<text x="25" y="35" font-size="22">S4R   /   Step 2   /   14 ms     ·     Reference XY coordinates</text>']
    for i,title in enumerate(['Abaqus/Explicit','DGFEM','Absolute difference of displayed values']):
        svg.append(f'<text x="{25+430*i}" y="72" font-size="18">{title}</text>')
    for j,(title,a,b) in enumerate(rows):
        y = 106+j*218
        top = max(a.max(),b.max())
        svg.append(f'<text x="25" y="{y}" font-size="15">{title}</text>')
        for i,array in enumerate([a,b,abs(a-b)]):
            x = 25+430*i
            limit = top if i<2 else array.max()
            for points,v in zip(xy,array):
                poly = ' '.join(f'{x+r:.2f},{y+149-q:.2f}' for r,q in points)
                svg.append(f'<polygon points="{poly}" stroke="#20334a" stroke-width=".3" fill="{shade(v/limit)}"/>')
            for k in range(100):
                svg.append(f'<rect x="{x+2*k}" y="{y+165}" width="2.1" height="8" fill="{shade(k/99)}"/>')
            svg.append(f'<text x="{x+205}" y="{y+174}" font-size="13">0 to {limit:.5g}   max {array.max():.5g}</text>')
    Path('p37.svg').write_text('\n'.join(svg+['</g></svg>']),encoding='utf8')


if __name__=='__main__':
    plot()
