"""Reduced mesh for the original FSW two-step benchmark. Coordinates are built in millimetres."""
from collections import Counter, defaultdict
import argparse
import hashlib
import math
from pathlib import Path
import re

import numpy as np

SOURCE = 'b559a0492b0b5cd93d7d3424939d8a24179ad0b2202b7fe22d4c1c0b8dd459a7'


def numbers(out, ids):
    ids = list(ids)
    assert len(ids) and len(set(ids))==len(ids)
    for i in range(0,len(ids),16):
        out.append(', '.join(map(str,ids[i:i+16])))


def table(out, coords):
    for i,p in enumerate(coords,1):
        out.append('%d, '%i+', '.join('%.12g'%(v*.001) for v in p))


def part(out,name,points,cells,tool=False):
    out.extend(['*Part, name='+name,'*Node'])
    table(out,points)
    out.append('*Element, type='+('C3D4T' if tool else 'C3D8RT'))
    for i,c in enumerate(cells,1):
        out.append(', '.join(map(str,[i,*c])))
    if tool:
        rp = str(len(points)+1)
        out.extend(['*Node',rp+', 0., -0.0399999991, 0.','*Nset, nset=tool-RefPt_, internal',rp+','])
    out.extend(['*Nset, nset=Set-1, generate',f'1, {len(points)}, 1',
                '*Elset, elset=Set-1, generate',f'1, {len(cells)}, 1',
                '*Solid Section, elset=Set-1, '+('material=tool' if tool else 'controls=EC-1, material=plate'),
                ',', '*End Part'])


def plate(out,side):
    # Refine towards the butt joint on both plates. Preserve S1...S6 and the original instance locations.
    half = np.array([0.,2.5,5.,10.,18.,30.,50.])
    off = -45. if side==1 else 5.
    xs = (-half[::-1] if side==1 else half)-off
    zs = np.linspace(100.,0.,41)
    ys = [-5.,-2.5,0.]
    nx,ny,nz = len(xs)-1,len(ys)-1,len(zs)-1
    ids = np.arange(1,(nx+1)*(nz+1)*(ny+1)+1).reshape(nx+1,nz+1,ny+1)
    points = [(x,y,z) for x in xs for z in zs for y in ys]
    elems = []
    sets = defaultdict(list)
    outer = 0 if side==1 else nx
    fixed = np.union1d(ids[:,:,0],ids[outer,:,:])
    fixed_e = []
    for i in range(nx):
        for k in range(nz):
            for j in range(ny):
                elems.append([ids[u,k+v,j+w] for u in (i+1,i) for v,w in ((0,0),(0,1),(1,1),(1,0))])
                e = len(elems)
                if j==0 or i==outer or i+1==outer:
                    fixed_e.append(e)
                for face,ok in enumerate((i+1==nx,i==0,k==0,j+1==ny,k+1==nz,j==0),1):
                    if ok:
                        sets[face].append(e)
    assert len(fixed)==(nx+1+ny)*(nz+1) and len(fixed_e)==(nx+ny-1)*nz
    part(out,'plate%d'%side,points,elems)
    return len(points),fixed,fixed_e,sets


def tool_mesh(out):
    # Square pin, horizontal annular shoulder and 24-sided approximation of the circular shank.
    a = 2.475
    core = [(x,z) for z in (-a,0.,a) for x in (-a,0.,a)]
    edges = [0,1,2,5,8,7,6,3]
    rim = []
    for i in range(24):
        angle = math.pi*(-.75+i/12.)
        rim.append((10.*math.cos(angle),10.*math.sin(angle)))
    triangles = []
    for j in (0,1,3,4):
        triangles.extend([(j,j+1,j+4),(j,j+4,j+3)])
    for i,p in enumerate(edges):
        b = edges[(i+1)%len(edges)]
        r,s,t,u = [9+(3*i+k)%24 for k in range(4)]
        triangles.extend([(p,r,s),(p,s,b),(b,s,t),(b,t,u)])
    # Limit shank aspect ratios. Only the interior grid above the shoulder expands.
    levels = [0.,2.5,5.,15.,26.5,38.25,50.]
    points, layers = [],[]
    for y in levels:
        layers.append(len(points))
        grid = [(1.2*x,1.2*z) for x,z in core] if y>5. else core
        for x,z in (grid if y<5. else grid+rim):
            points.append((x,-39.9999991 if y==0. else y-40.,z))
    points = np.array(points)
    cells = []
    # Even permutations vary the local exterior face number without changing a tetrahedron.
    # Keep all four original S1...S4 subsets on the shank, pin and shoulder.
    orders = ((0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0))
    for i,lower in enumerate(layers[:-1]):
        upper = layers[i+1]
        for tri in (triangles[:8] if i<2 else triangles):
            # All shared prism sides use the same diagonal, independent of face orientation.
            p,r,s = sorted(tri)
            for v in ([lower+p,lower+r,lower+s,upper+s],[lower+p,lower+r,upper+r,upper+s],
                      [lower+p,upper+p,upper+r,upper+s]):
                x = points[v]
                det = np.linalg.det(x[1:]-x[0])
                assert abs(det)>1.e-6
                if det<0.:
                    v[0],v[1] = v[1],v[0]
                order = orders[len(cells)%4]
                cells.append([v[k]+1 for k in order])
    tetra = points[np.asarray(cells)-1]
    local_faces = [(0,1,2),(0,3,1),(1,3,2),(2,3,0)]
    tri = tetra[:,np.asarray(local_faces)]
    normals = np.cross(tri[:,:,1]-tri[:,:,0],tri[:,:,2]-tri[:,:,0])
    normals /= np.linalg.norm(normals,axis=2)[:,:,None]
    i,j = np.triu_indices(4,1)
    angles = np.rad2deg(np.arccos(np.clip(-(normals[:,i]*normals[:,j]).sum(2),-1.,1.)))
    if not (10. < angles.min() and angles.max() < 160.):
        raise ValueError('Poor tool tetrahedron dihedral angles')
    print('Tool dihedral angles (deg)',angles.min(),angles.max())
    faces = defaultdict(list)
    for e,conn in enumerate(cells,1):
        for j,local in enumerate(local_faces,1):
            faces[tuple(sorted(conn[k] for k in local))].append((e,j))
    surfaces = defaultdict(list)
    area = Counter()
    for tri,labels in faces.items():
        assert len(labels) in (1,2)
        if len(labels)==2:
            continue
        x = points[np.array(tri)-1]
        y = x[:,1]+40.
        e,j = labels[0]
        names = ['Surf-8']
        if np.allclose(y,5.):
            names.append('mas2')
        elif max(y)<=5.00001:
            names.append('mas')
        for name in names:
            surfaces[name,j].append(e)
            area[name] += .5*np.linalg.norm(np.cross(x[1]-x[0],x[2]-x[0]))
    disk = 1200.*math.sin(math.pi/12)
    assert abs(area['mas']-(4*a*a+8*a*5))<1.e-4
    assert abs(area['mas2']-(disk-4*a*a))<1.e-6
    assert abs(area['Surf-8']-(area['mas']+area['mas2']+disk+45.*24*20*math.sin(math.pi/24)))<1.e-5
    part(out,'tool',points,cells,True)
    return len(points),len(cells),surfaces


def assembly(out,plates,tool,base):
    n,e,sets = tool
    out.extend(base[base.index('*Assembly, name=Assembly'):base.index('*Nset, nset=Set-3, instance=plate1-1')].splitlines())
    for kind,j in [('Nset',1),('Elset',2)]:
        for side,p in enumerate(plates,1):
            out.append(f'*{kind}, {kind.lower()}=Set-3, instance=plate{side}-1')
            numbers(out,p[j])
    for name,count in [('plate1-1',plates[0][0]),('plate2-1',plates[1][0]),('tool-1',n)]:
        out.extend([f'*Nset, nset="all  node", instance={name}, generate',f'1, {count}, 1'])
    out.extend(['*Nset, nset=b_Set-2, instance=tool-1, generate',f'1, {n}, 1',
                '*Elset, elset=b_Set-2, instance=tool-1, generate',f'1, {e}, 1',
                '*Nset, nset=r, instance=tool-1',f'{n+1},'])
    for s in range(3,8):
        name = f'Surf-{s}'
        indices = {3:[1],4:[2],5:[4],6:[4],7:[1,6,2,4,3,5]}[s]
        for j in indices:
            for side in ([1,2] if s==7 else [1+(s-3)%2]):
                out.append(f'*Elset, elset=_{name}_S{j}, internal, instance=plate{side}-1')
                numbers(out,plates[side-1][3][j])
        out.append('*Surface, type=ELEMENT, name='+name)
        out.extend(f'_{name}_S{j}, S{j}' for j in indices)
    for name in ['Surf-8','mas','mas2']:
        indices = [i for i in (3,4,2,1) if sets[name,i]]
        for j in indices:
            out.append(f'*Elset, elset=_{name}_S{j}, internal, instance=tool-1')
            numbers(out,sets[name,j])
        out.append('*Surface, type=ELEMENT, name='+name)
        out.extend(f'_{name}_S{j}, S{j}' for j in indices)


def generate(src,root):
    original = src.read_bytes()
    assert hashlib.sha256(original).hexdigest()==SOURCE
    base = original.decode('latin1')
    out = ['*Heading','** P46 J | FSW quick mesh, original two-step schedule and physical input',
           '*Preprint, echo=NO, model=NO, history=NO, contact=NO']
    plates = [plate(out,k) for k in (1,2)]
    tool = tool_mesh(out)
    assembly(out,plates,tool,base)
    # Preserve the original input bytes from rigid body through the end of Step-2.
    tail = base[base.index('*Rigid Body,'):]
    deck = '\r\n'.join(out)+'\r\n'+tail
    def keywords(text):
        return re.findall(r'^\*([^*,\r\n]+)',text,re.M)
    if keywords(base)!=keywords(deck):
        raise ValueError('Keyword sequence differs from the source')
    def subsets(text):
        return Counter(re.findall(r'^\*(?:Elset|Nset|Surface),[^\r\n]*',text,re.M))
    def normalize(text):
        return text.replace(', generate','')
    if subsets(normalize(base))!=subsets(normalize(deck)):
        raise ValueError('The set or surface definitions differ from the source')
    token = '*Contact Pair,'
    pair = token+' DGFEM FORMULATION=EXPLICIT PAIR,'
    assert deck.count(token)==4 and deck.count('*End Step')==2
    root.mkdir(exist_ok=True,parents=True)
    for name,data in [('abaqus',deck),('dgfem',deck.replace(token,pair))]:
        output = root/('FSW_quick_'+name+'.inp')
        with output.open('xb') as fp:
            fp.write(data.encode('latin1'))
        print(output,len(data),'bytes')
    print('node counts',plates[0][0],plates[1][0],tool[0]+1,'tool elements',tool[1])


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source',type=Path)
    parser.add_argument('dest',type=Path)
    args = parser.parse_args()
    generate(args.source,args.dest)
