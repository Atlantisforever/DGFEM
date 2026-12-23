"""P46 F. SI units. Generate independent INP files for Abaqus/Explicit and DGFEM."""
from pathlib import Path
import math
import sys

table = """0.30,,,25.
0.28,,,100.
0.26,,,200.
0.24,,,300.
0.22,,,400.
0.20,,,500.
0.18,,,600.
0.16,,,700.
0.14,,,800.
0.12,,,900.
0.10,,,1000.
0.08,,,1200.
0.06,,,1300.
0.04,,,1400."""
radius = .01
sides = 16
dt = 1.e-7
duration = 1.e-5
slope = 1.e12


def box(r, z):
    return [(i*r, j*r, z+h) for h in (0., .01)
            for i, j in ((-1,-1), (1,-1), (1,1), (-1,1))]


def mesh(disk):
    if not disk:
        return box(radius,0.), [list(range(11,19))]
    # Each tetrahedron shares the axis. Only the outer ring carries torque.
    nodes = [(0.,0.,0.), (0.,0.,.01)]
    elems = []
    for i in range(sides):
        angle = math.tau*i/sides
        nodes.append((radius*math.cos(angle), radius*math.sin(angle), 0.))
        elems.append([11,13+i,13+(i+1)%sides,12])
    return nodes, elems


def deck(disk=False, kn=1.e12, weight=0, temps=(25.,25.), kt=slope,
         moves=None, width=.03, law=table, reverse=False, intervals=10):
    nodes, elems = mesh(disk)
    data = ['*Heading','P46 F thermal contact','*Physical Constants,absolute zero=-273.15']
    for name, start, points in [('BASE',1,box(width,-.01)),('BODY',11,nodes)]:
        data.append('*Node,nset='+name)
        for i,p in enumerate(points,start):
            data.append('%d,%.16g,%.16g,%.16g'%(i,*p))
    data += ['*Node,nset=RP','90,0.,0.,0.', '*Element,type=C3D8RT,elset=PLATE',
             '1,1,2,3,4,5,6,7,8','*Element,elset=TOOL,type='+('C3D4T' if disk else 'C3D8RT')]
    for i,e in enumerate(elems,2):
        data.append(','.join(map(str,[i]+e)))
    data += ['*Solid Section,elset=PLATE,material=METAL',',',
             '*Solid Section,elset=TOOL,material=METAL',',',
             '*Surface,type=ELEMENT,name=WORK','PLATE,S2',
             '*Surface,type=ELEMENT,name=TIP','TOOL,S1',
             '*Rigid Body,ref node=RP,elset=TOOL',
             '*Material,name=METAL','*Density','7800.,','*Elastic','2.e11,0.3',
             '*Conductivity','40.,','*Specific Heat','460.,',
             '*Surface Interaction,name=INTPROP']
    if law:
        data += ['*Friction'+('' if kt is None else f',shear traction slope={kt}'),law]
    data += ['*Surface Behavior,pressure-overclosure=LINEAR',f'{kn},',
             '*Initial Conditions,type=TEMPERATURE',f'BASE,{temps[0]}',f'BODY,{temps[1]}',
             '*Boundary','BASE,1,3']
    pair = '*Contact Pair,interaction=INTPROP,mechanical constraint=PENALTY,cpset=PAIR'
    if weight is not None:
        pair += f',weight={weight}'
    if moves is None:
        moves = [(0.,-1.), (1.,0.)]
    for j,(speed, normal) in enumerate(moves):
        data += [f'*Step,name=STEP{j+1},nlgeom=YES',
                 '*Dynamic Temperature-Displacement,Explicit,Direct User Control',
                 f'{dt},{duration}', '*Boundary,type=VELOCITY',
                 f'RP,1,1,{0. if disk else speed}', 'RP,2,2,0.', f'RP,3,3,{normal}',
                 'RP,4,5,0.', f'RP,6,6,{speed/radius if disk else 0.}']
        if not j:
            data += [pair,'WORK,TIP' if reverse else 'TIP,WORK']
        data += [f'*Output,field,number interval={intervals}', '*Node Output','U,V,A,RF,NT',
                 '*Contact Output,cpset=PAIR','CSTRESS,CFORCE',
                 '*Output,history,frequency=10','*Energy Output','ALLFD','*End Step']
    return '\n'.join(data)+'\n'


def isothermal(text):
    # These analytical Coulomb checks assume a fixed interface temperature.
    # The independent ODB comparisons retain the default heating and feedback.
    return text.replace('*Initial Conditions', '*Gap Heat Generation\n0.,0.5\n*Initial Conditions', 1)


def crossing():
    # Slide the right two probes through a facet boundary during elastic stick.
    text = deck(moves=[(0,-1),(.2,0)], intervals=10)
    text = text.replace('*Initial Conditions',
                        '*Contact Damping,definition=CRITICAL DAMPING FRACTION\n0.,\n*Initial Conditions')
    n = 4
    nodes = ['*Node,nset=BASE']
    elems = ['*Element,type=C3D8RT,elset=PLATE']
    def label(i,j,k):
        return 101+i+(n+1)*(j+(n+1)*k)
    for k in range(2):
        for j in range(n+1):
            for i in range(n+1):
                nodes.append('%d,%.14g,%.14g,%.14g'%(label(i,j,k),.015*(i-2),.015*(j-2),.01*(k-1)))
    for j in range(n):
        for i in range(n):
            ids = [label(i+a,j+b,k) for k in (0,1) for a,b in ((0,0),(1,0),(1,1),(0,1))]
            elems.append(','.join(map(str,[101+i+n*j]+ids)))
    nodes.append('*Node,nset=BODY')
    for i,(x,y,z) in enumerate(box(radius,0.),11):
        nodes.append(f'{i},{x-radius-.000001},{y},{z}')
    nodes.extend(['*Node,nset=RP','90,-.010001,0.,0.'])
    return (text[:text.index('*Node,')]+'\n'.join(nodes+elems)+'\n'
            +text[text.index('*Element,elset=TOOL'):])


def cases():
    for disk, name in [(False,'slide'),(True,'spin')]:
        for exp in (9,12):
            yield f'F_{name}_{exp}', deck(disk,10.**exp,temps=(100.,200.))
            # Omit WEIGHT and the tangential slope, like FSW.inp.
            yield f'run{int(disk)}{exp}', deck(disk,10.**exp,weight=None,
                                              temps=(100.,200.),kt=None,moves=[(1.,-1.)])


if __name__ == '__main__':
    root = Path(sys.argv[1])
    root.mkdir(parents=True,exist_ok=True)
    for name, text in cases():
        (root/(name+'.inp')).write_text(text,encoding='ascii')
