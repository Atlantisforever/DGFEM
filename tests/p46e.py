"""P46-E. Run in a dedicated test directory. Dimensions in consistent SI units."""
from pathlib import Path

cube=[(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
tet=[cube[i] for i in (0,1,3,4)]
omega=(1.,-2.,3.)
trans=(.1,-.2,.3)
zero=(0.,)*3
cen=(.5,)*3
off=(.25,-.75,.375)

def deck(points=cube,ref=cen,speed=zero,spin=zero,bc=None,hot=False,extra='',dt=.0001,end=.01,after=''):
    kind='C3D8RT' if len(points)==8 else 'C3D4T'
    s=['*Heading','P46 E rigid thermal motion','*Physical Constants,absolute zero=-273.15','*Node,nset=GRID']
    for i,p in enumerate(points,1):
        s.append('%d,%.15g,%.15g,%.15g'%(i,*p))
    s+=['*Node,nset=RP','90,%.15g,%.15g,%.15g'%ref,
        '*Element,type='+kind+',elset=TOOL','1,'+','.join(map(str,range(1,len(points)+1))),
        '*Solid Section,elset=TOOL,material=METAL',',','*Rigid Body,ref node=RP,elset=TOOL',
        '*Material,name=METAL','*Density','2.,','*Elastic','200000.,0.3','*Conductivity','1.,',
        '*Specific Heat','3.,', '*Initial Conditions,type=TEMPERATURE']
    if hot:
        for i,p in enumerate(points,1):
            s.append(f'{i},{20+10*p[0]}.')
    else:
        s.append('GRID,20.')
    if extra:
        s.append(extra)
    if bc is None:
        bc='*Boundary,type=VELOCITY\n'+'\n'.join(f'RP,{i},{i},{x}' for i,x in enumerate(speed+spin,1))
    s+=['*Step,name=DRIVE,nlgeom=YES','*Dynamic Temperature-Displacement,Explicit,Direct User Control',
        f'{dt},{end}',bc,'*Output,field,number interval=5','*Node Output','U,V,A,RF,NT','*End Step']
    if after:
        s.append(after)
    return '\n'.join(s)+'\n'

def second(bc,duration=.01,dt=.0001):
    return f"""*Step,name=NEXT,nlgeom=YES
*Dynamic Temperature-Displacement,Explicit,Direct User Control
{dt},{duration}
{bc}
*Output,field,number interval=5
*Node Output
U,V,A,RF,NT
*End Step"""

def cases():
    yield 'E01', deck(speed=trans)
    for i in range(3):
        yield f'E0{i+2}',deck(spin=tuple(5. if i==j else 0. for j in range(3)))
    yield 'E05',deck(spin=omega)
    yield 'E06',deck(speed=trans,spin=omega)
    yield 'E07',deck(ref=off,spin=omega)
    yield 'E08',deck(extra='*Amplitude,name=Ramp\n0.,0.,.01,1.',
        bc='*Boundary,type=VELOCITY,amplitude=Ramp\nRP,1,5,0.\nRP,6,6,10.')
    twin=deck(speed=trans,spin=omega).replace('*Material,name=METAL','''*Node,nset=OTHER
11,2.,0.,0.
12,3.,0.,0.
13,2.,1.,0.
14,2.,0.,1.
*Node,nset=RP2
91,2.,0.,0.
*Element,type=C3D4T,elset=SECOND
2,11,12,13,14
*Solid Section,elset=SECOND,material=METAL
,
*Rigid Body,ref node=RP2,elset=SECOND
*Material,name=METAL''').replace('GRID,20.', 'GRID,20.\nOTHER,30.').replace('*Output,field','RP2,1,5,0.\nRP2,6,6,-3.\n*Output,field')
    yield 'E09',twin
    yield 'E10',deck(spin=(3.,0.,0.),after=second('*Boundary,type=VELOCITY\nRP,4,4,0.\nRP,5,5,2.'))
    yield 'E11',deck(points=tet,hot=True)
    yield 'E12',deck(points=tet,hot=True,spin=omega,speed=trans)
    yield 'E13',deck(bc='*Boundary\nRP,ENCASTRE\n*Cload\n2,2,8.\nRP,4,4.')
    yield 'E14',deck(bc='*Cload\nRP,1,6.')
    yield 'E15',deck(ref=off,extra='*Amplitude,name=PLUNGE\n0.,0.,.51,.0051\n*Amplitude,name=TRAVEL\n0.,0.,7.,.07',
        bc='*Boundary,amplitude=PLUNGE\nRP,1,1\nRP,2,2,-1.\nRP,3,4\nRP,6,6\n*Boundary,type=VELOCITY\nRP,5,5,105.',
        end=1.,after=second('*Boundary,amplitude=TRAVEL\nRP,1,2\nRP,3,3,-1.\nRP,4,4\nRP,6,6',7.))
    yield 'E16',deck(ref=(0.,0.,0.),bc='*Boundary\nRP,1,5\n*Cload\nRP,6,4.')
    yield 'E17',deck(hot=True,spin=omega)
    yield 'E18',deck(hot=True)
    yield 'E19',deck(bc='*Boundary\nRP,ENCASTRE\n1,11,11,40.')
    yield 'E20',deck(extra='*Amplitude,name=TURN\n0.,0.,.01,7.',
        bc='*Boundary,amplitude=TURN\nRP,1,5\nRP,6,6,1.')
    yield 'E21',deck(points=tet,ref=(0.,0.,0.),bc='*Boundary\nRP,4,6\n*Cload\nRP,2,1.')
    yield 'E22',deck(spin=omega,dt=.001,end=.2).replace('Explicit,Direct User Control\n0.001,0.2','Explicit\n,0.2, ,0.001')
    brick=[(2*x,y,3*z) for x,y,z in cube]
    yield 'E23',deck(points=brick,ref=(1.,.5,1.5),spin=omega)
    yield 'E24',deck(points=brick,ref=(1.,.5,1.5),
        bc='*Boundary\nRP,1,3\n*Cload\nRP,4,10.\nRP,5,20.\nRP,6,30.')
    yield 'E25',deck(ref=off,extra='*Amplitude,name=Ramp\n0.,0.,.01,1.',
        bc='*Boundary,type=VELOCITY,amplitude=Ramp\nRP,1,5,0.\nRP,6,6,10.')
    yield 'E26',deck(points=tet,ref=(.25,.25,.25),extra='*Amplitude,name=Ramp\n0.,0.,.01,1.',
        bc='*Boundary,type=VELOCITY,amplitude=Ramp\nRP,1,5,0.\nRP,6,6,10.')
    # Both bodies have exactly the same local element and node labels.
    src=deck()
    mesh=src[src.index('*Node,'):src.index('*Rigid Body')]
    mats=src[src.index('*Material'):src.index('GRID,20.')]
    yield 'E27',f"""*Heading
Repeated independent instances
*Part,name=BLOCK
{mesh}*End Part
*Assembly,name=ASSEMBLY
*Instance,name=A,part=BLOCK
*End Instance
*Instance,name=B,part=BLOCK
3.,0.,0.
*End Instance
*Rigid Body,ref node=A.RP,elset=A.TOOL
*Rigid Body,ref node=B.RP,elset=B.TOOL
*End Assembly
{mats}A.GRID,20.
B.GRID,35.
*Step,name=DRIVE,nlgeom=YES
*Dynamic Temperature-Displacement,Explicit,Direct User Control
0.0001,0.01
*Boundary,type=VELOCITY
A.RP,1,5,0.
A.RP,6,6,5.
B.RP,1,1,-2.
B.RP,2,6,0.
*Output,field,number interval=5
*Node Output
U,V,A,RF,NT
*End Step
"""

if __name__=='__main__':
    for name,src in cases():
        Path(name+'.inp').write_text(src)
