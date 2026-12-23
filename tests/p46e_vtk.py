"""Run with pvpython tests/p46e_vtk.py path/to/DGFEM.exe [FSW/test].
Use only temporary copies. Read the production writer's files with VTK itself.
"""
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from p46e import cases


def read(path):
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.ReadAllTensorsOn()
    reader.ReadAllFieldsOn()
    reader.Update()
    grid = reader.GetOutput()
    assert not reader.GetErrorCode() and grid.GetNumberOfCells(), path
    data = {'xyz': [grid.GetPoint(i) for i in range(grid.GetNumberOfPoints())]}
    for attrs, count in [(grid.GetFieldData(), 1),
                         (grid.GetPointData(), grid.GetNumberOfPoints()),
                         (grid.GetCellData(), grid.GetNumberOfCells())]:
        for k in range(attrs.GetNumberOfArrays()):
            arr = attrs.GetArray(k)
            name = arr.GetName()
            assert arr.GetNumberOfTuples() == count and name not in data, (path, name)
            values = [arr.GetTuple(i) for i in range(count)]
            assert all(math.isfinite(v) for row in values for v in row), (path, name)
            if arr.GetNumberOfComponents() == 1:
                values = [v[0] for v in values]
            data[name] = values
    return data


def solve(exe, name, text, flag='-vtk'):
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        path = root/(name+'.inp')
        path.write_text(text)
        cmd = [exe, path]
        if flag:
            cmd.append(flag)
        proc = subprocess.run(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(name + '\n' + proc.stdout.decode(errors='replace')[-1400:])
        initial = root/(name+'_initial.vtk')
        assert initial.exists() == (flag == '-vtk'), name
        if initial.exists():
            assert 'TimeValue' not in read(initial)
        frames = {}
        for p in root.glob('*.vtk'):
            if p == initial:
                continue
            frame = read(p)
            step, num = int(frame['Step'][0]), int(frame['StepFrame'][0])
            assert p.name == f'{name}_step{step}_{num}.vtk', p
            frames[step, num] = frame
        return frames


def close(a, b):
    assert math.isclose(a, b, rel_tol=1.e-10, abs_tol=1.e-11), (a,b)


def all_cases(exe, jobs):
    count = 0
    for name, text in jobs.items():
        frames = solve(exe, name, text)
        steps = text.split('*Step,')[1:]
        assert len(frames) == 6*len(steps), name
        count += len(frames)
        origin = frames[1,0]['xyz']
        total = 0.
        for step, src in enumerate(steps,1):
            duration = float(src.splitlines()[2].split(',')[1])
            if step > 1:
                assert frames[step,0]['xyz'] == frames[step-1,5]['xyz']
            for j in range(6):
                f = frames[step,j]
                close(f['StepTime'][0], duration*j/5)
                close(f['TimeValue'][0], total+duration*j/5)
                assert f['Frame'] == [(step-1)*6+j]
                assert set('U V A UR VR AR RF RM NT11'.split()) <= f.keys(), name
                assert f['RigidReference'] == f['RM_VALID'] == f['RF_VALID']
                assert len(set(f['ModelNodeId'])) == len(origin)
                for i, pos in enumerate(f['xyz']):
                    assert f['NT11_VALID'][i] + f['RigidReference'][i] == 1
                    for k in range(3):
                        close(pos[k], origin[i][k] + f['U'][i][k])
            total += duration
        end = frames[1,5]
        if name == 'E13':
            i = end['ExternalNodeId'].index(90)
            assert end['RF'][i] == (0.,-8.,0.) and end['RM'][i] == (-8.,0.,-4.)
        if name == 'E15':
            assert frames[1,3]['Increment'] == [6000] and frames[2,5]['TimeValue'] == [8.]
        if name == 'E27':
            assert end['ExternalNodeId'].count(1) == 2
            assert end['NT11'].count(20.) == end['NT11'].count(35.) == 8
    print(f'{len(jobs)} rigid decks, {count} transient frames passed')


def field_checks(exe, jobs):
    req = 'U,V,A,RF,NT'
    heat = 'NT11,RFL\n*Element Output\nHFL,TEMP,S,PEEQ'
    frames = solve(exe,'spin',jobs['E17'].replace(req,heat))
    start, end = frames[1,0], frames[1,5]
    assert start['NT11'][:8] == [20.,30.,30.,20.]*2
    for a,b in zip(start['HFL'][0],(-10.,0.,0.)):
        close(a,b)
    assert 'S' not in end and 'PEEQ' not in end
    close(end['TEMP'][0],25.)
    delta = end['NT11'][1]-end['NT11'][0]
    assert 0. < delta < 10.
    for k in range(3):
        close(end['HFL'][0][k], -delta*(end['xyz'][1][k]-end['xyz'][0][k]))
    f = solve(exe,'fixed',jobs['E19'].replace(req,heat))[1,5]
    assert f['NT11'][0] == 40. and f['RFL'][0] > 0. and not any(f['RFL'][1:])
    sub = '*Node Output,nset=B.RP\nU\n*Element Output,elset=A.TOOL\nHFL,TEMP'
    f = solve(exe,'sets',jobs['E27'].replace('*Node Output\n'+req,sub))[1,5]
    assert f['U_VALID'].count(1) == 1 and f['HFL_VALID'] == f['TEMP_VALID'] == [1,0]
    close(f['U'][f['U_VALID'].index(1)][0],-.02)
    close(f['TEMP'][0],20.)
    assert 'NT11' not in f
    # A rigid brick and a deformable tetrahedron conduct heat, only the latter has stress.
    mixed = jobs['E09'].replace('*Rigid Body,ref node=RP2,elset=SECOND\n','')
    mixed = mixed.replace('RP2,1,5,0.\nRP2,6,6,-3.','*Cload\n11,1,.25')
    f = solve(exe,'mixed',mixed.replace(req,heat))[1,5]
    assert f['S_VALID'] == [0,1] and f['S_MISES'][1] > 0.
    assert f['TEMP'] == [20.,30.] and len(f['HFL']) == 2
    # Zero plastic work in a deformable cell is valid, unlike a rigid cell's filler.
    jc = '*Plastic,hardening=JOHNSON COOK\n100.,50.,0.5,1.,1000.,20.\n'
    mixed = mixed.replace('*Conductivity',jc+'*Conductivity')
    f = solve(exe,'plastic',mixed.replace(req,heat+',PE,YIELDS,PENER'))[1,0]
    assert f['PE_VALID'] == f['YIELDS_VALID'] == f['PENER_VALID'] == [0,1]
    assert f['PENER'] == [0.,0.]
    close(f['YIELDS'][1],100.*(1.-10./980.))
    # The reference point can itself be a thermal mesh node.
    src = jobs['E17'].replace('*Node,nset=RP\n90,0.5,0.5,0.5','*Nset,nset=RP\n1')
    f = solve(exe,'embedded',src)[1,0]
    assert 'NT11_VALID' not in f and f['NT11'][f['RigidReference'].index(1)] == 20.
    src = jobs['E01']
    assert not solve(exe,'off',src,'-novtk')
    assert not solve(exe,'hist',src.replace('field,number interval=5','history,frequency=1'))
    frames = solve(exe,'freq',src.replace('number interval=5','frequency=33'),'')
    assert [frames[1,j]['Increment'][0] for j in range(5)] == [0,33,66,99,100]
    frames = solve(exe,'exact',src.replace('number interval=5','time interval=.00315,time marks=YES'))
    for i,t in enumerate([0.,.00315,.0063,.00945,.01]):
        close(frames[1,i]['StepTime'][0],t)
    print('Spatial heat flux, reaction, region, frequency, exact time, history and -novtk passed')


def axial(exe):
    # Permuting the loading axis should permute S and PE, without producing shear.
    text = Path(__file__).with_name('jc_c3d8rt.inp').read_text()
    head,tail = text.split('*Boundary,type=VELOCITY\n')
    output = '*Output,' + tail.split('*Output,',1)[1].replace('S,PEEQ','S,PEEQ,PE,PENER')
    for axis,face in enumerate(({2,3,6,7},{3,4,7,8},{5,6,7,8}),1):
        bc = [f'ALL,{k},{k},0.' for k in (1,2,3) if k!=axis]
        bc.extend(f'{n},{axis},{axis},{int(n in face)}.' for n in range(1,9))
        inp = head+'*Boundary,type=VELOCITY\n'+'\n'.join(bc)+'\n'+output
        frames = solve(exe,'axis'+str(axis),inp)
        for f in frames.values():
            for key in ('S','PE'):
                assert all(f[key][0][i]==0. for i in (1,2,3,5,6,7)), (axis,key)
        end = frames[1,10]
        assert end['PENER'][0]>0. and end['PEEQ'][0]>0.
        if axis==1:
            ref = end
        for key in ('S','PE'):
            for k in range(3):
                close(end[key][0][4*((axis-1+k)%3)],ref[key][0][4*k])
        for key in ('PENER','PEEQ','TEMP'):
            close(end[key][0],ref[key][0])
    print('Axial plastic response passed in all three directions')


def solids(exe, folder):
    for typ in ('C3D4T','C3D8RT'):
        path = Path(__file__).with_name('jc_'+typ.lower()+'.inp')
        frames = solve(exe,typ,path.read_text())
        f = frames[1,10]
        assert len(frames) == 11 and f['S_MISES'][0] > 0 and f['PEEQ'][0] > 0
        assert len(f['S'][0]) == 9 and len(f['HFL'][0]) == 3
        close(f['TEMP'][0],sum(f['NT11'])/len(f['NT11']))
        if folder:
            path = Path(folder)/(typ+'_gradient.inp')
            frames = solve(exe,path.stem,path.read_text())
            assert len(frames) == 21 and len(frames[1,20]['TEMP']) > 1
            assert set('NT11 RFL RF HFL TEMP S S_MISES'.split()) <= frames[1,20].keys()
        print(typ,'deformable fields passed')


if __name__ == '__main__':
    exe = Path(sys.argv[1]).resolve()
    jobs = dict(cases())
    all_cases(exe,jobs)
    field_checks(exe,jobs)
    axial(exe)
    solids(exe,sys.argv[2] if len(sys.argv)>2 else None)
