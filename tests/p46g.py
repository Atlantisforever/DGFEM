"""P46 G. Reproducible SI inputs shared by Abaqus/Explicit and DGFEM."""
from pathlib import Path
import sys
from p46f import deck


def cooling(tet=False, steps=1):
    # All faces of a cube or a regular tetrahedron. Uniform initial T remains uniform.
    if tet:
        rows = ['1,0.,0.,0.','2,.01,0.,0.','3,.005,.008660254037844386,0.',
                '4,.005,.002886751345948129,.00816496580927726',
                '*Element,type=C3D4T,elset=SOLID', '1,1,2,3,4']
    else:
        rows = [f'{i+1},{.01*x},{.01*y},{.01*z}' for i,(x,y,z) in enumerate(
                [(a,b,c) for c in (0,1) for a,b in ((0,0),(1,0),(1,1),(0,1))])]
        rows += ['*Element,type=C3D8RT,elset=SOLID','1,1,2,3,4,5,6,7,8']
    data = ['*Heading','P46 G uniform cooling','*Physical Constants,absolute zero=-273.15',
            '*Node,nset=ALLN'] + rows
    data += ['*Solid Section,elset=SOLID,material=MAT',',',
             '*Surface,type=ELEMENT,name=AIR']
    data += [f'SOLID,S{i}' for i in range(1,5 if tet else 7)]
    data += ['*Material,name=MAT','*Density','1000.,','*Elastic','1.e6,0.25',
             '*Conductivity','1.,','*Specific Heat','1000.,',
             '*Initial Conditions,type=TEMPERATURE','ALLN,100.',
             '*Boundary','ALLN,1,3']
    for i in range(steps):
        data.extend([f'*Step,name=COOL{i+1},nlgeom=YES',
                     '*Dynamic Temperature-Displacement,Explicit,Direct User Control',
                     '1.e-5,1.e-3'])
        if not i:
            data += ['*Sfilm','AIR,F,20.,100000.']
        data += ['*Output,field,number interval=10','*Node Output','NT,RFL',
                 '*Element Output','HFL,TEMP','*End Step']
    return '\n'.join(data)+'\n'


def rubbing(disk, gap=None, weight=0., moves=None):
    # Pressure rises while the tool slides. Use constant mu to isolate conversion and partition.
    text = deck(disk, weight=weight, law='0.3,', temps=(0.,0.), moves=moves or [(1.,-1.)])
    if gap is not None:
        text = text.replace('*Initial Conditions', '*Gap Heat Generation\n'+gap+'\n*Initial Conditions')
    text = text.replace('U,V,A,RF,NT','U,V,A,RF,NT,RFL')
    return text


def cases():
    return {'G_cube': cooling(), 'G_tet': cooling(True),
            'G_spin': rubbing(True,'1.,0.5'), 'G_split': rubbing(False,'.8,.25'),
            'G_default': rubbing(False)}


if __name__=='__main__':
    root = Path(sys.argv[1])
    root.mkdir(parents=True, exist_ok=True)
    for name, text in cases().items():
        (root/(name+'.inp')).write_text(text, encoding='ascii')
