"""Finite contact kinematics through INP, explicit analysis and actual VTK fields (P46F)."""
import math
from pathlib import Path

from p46f import box, crossing, deck, isothermal, mesh, radius, sides
from p46f_check import close, exe
from p46f_surface import choose, methods, quiet
from p46e_vtk import solve


def shell_cycle():
    return Path(__file__).with_name('s4r').joinpath('contact_cycle.inp').read_text(encoding='ascii')


def checked(name, text):
    frames = solve(exe, name, text)
    assert len(frames)==11*text.upper().count('*STEP,'), name
    work = 0.
    for key in sorted(frames):
        f = frames[key]
        force, moment = residual(f)
        assert force<1.e-6 and moment<1.e-7, (name,key,force,moment)
        assert min(f['CPRESS'])>=0.
        assert f['CFRICWORK'][0]>=work
        work = f['CFRICWORK'][0]
    return frames


# Align both rigid centers after normal compression and tangential preload.
# All rotations are prescribed. Compare interface forces, excluding rigid inertia.
def rotate(method, weight):
    text = deck(weight=weight, moves=[(0.,-1.), (.1,0.), (0.,0.), (0.,0.)])
    refs = '*Node,nset=SUPPORT\n91,0.,0.,0.\n*Node,nset=RP\n90,-1.e-6,0.,1.e-5'
    text = text.replace('*Node,nset=RP\n90,0.,0.,0.', refs)
    text = text.replace('*Material,', '*Rigid Body,ref node=SUPPORT,elset=PLATE\n*Material,')
    steps = text.replace('BASE,1,3', 'SUPPORT,1,3').split('*Step,')
    for j in range(1, len(steps)):
        speed = math.pi/1.e-5 if j==4 else 0.
        rows = [f'{rp},4,4,0.\n{rp},5,5,{speed}\n{rp},6,6,0.' for rp in ('RP','SUPPORT')]
        steps[j] = steps[j].replace('RP,4,5,0.\nRP,6,6,0.0', '\n'.join(rows))
    return checked('rotate', choose('*Step,'.join(steps), method))


def net(f, name):
    tool = [v for i, v in zip(f['ExternalNodeId'], f[name]) if 10<i<90]
    return tuple(sum(values) for values in zip(*tool))


# Impose the same finite planar stretch and shear on both deformable bodies.
def stretch(method,disk=False):
    text=deck(disk,moves=[(0.,-1.),(0.,0.),(0.,0.)])
    text = text.replace('*Node,nset=RP\n90,0.,0.,0.\n','')
    text = text.replace('*Rigid Body,ref node=RP,elset=TOOL\n','').replace('*Boundary\nBASE,1,3\n','')
    steps=text.split('*Step,')
    for j in range(1,len(steps)):
        active=steps[j].split('*Boundary,type=VELOCITY\n')
        rows=[]
        for first,nodes in [(1,box(.03,-.01)),(11,mesh(disk)[0])]:
            for n,(x,y,z) in enumerate(nodes,first):
                vx=(.5*x+.3*y)/1.e-5 if j==2 else 0.
                vy=-.2*y/1.e-5 if j==2 else 0.
                vz=-1. if j==1 and first==11 else 0.
                rows.extend((f'{n},1,1,{vx}',f'{n},2,2,{vy}',f'{n},3,3,{vz}'))
        steps[j]=active[0]+'*Boundary,type=VELOCITY\n'+'\n'.join(rows)+'\n*'+active[1].split('*',1)[1]
    return checked('finite',choose('*Step,'.join(steps),method))


def edge(method):
    src = shell_cycle()
    src=src.replace('NAME=UPPER-1, PART=UPPER\n','NAME=UPPER-1, PART=UPPER\n1.08,0.,0.\n')
    src = src.replace('UPPER-1.ALLN,1,2','UPPER-1.ALLN,2,2')
    src = src.replace('UPPER-1.ALLN,3,3,-0.11','UPPER-1.ALLN,3,3,-0.11\nUPPER-1.ALLN,1,1,0.03')
    src=src.replace('*SURFACE BEHAVIOR','*FRICTION, SHEAR TRACTION SLOPE=21000.\n0.3,\n*SURFACE BEHAVIOR')
    return checked('edge',choose(src,method))


def residual(f):
    ef=em=0.
    for k in range(3):
        i,j=(k+1)%3,(k+2)%3
        for name in ('CNORMF','CSHEARF'):
            ef=max(ef,abs(sum(v[k] for v in f[name])))
        em=max(em,abs(sum(x[i]*(q[j]+s[j])-x[j]*(q[i]+s[i])
                    for x,q,s in zip(f['xyz'],f['CNORMF'],f['CSHEARF']))))
    return ef,em


def tilted(method):
    text=deck(law=None,weight=1.,moves=[(0.,-1.),(0.,0.)],intervals=10)
    lines=text.splitlines()
    first=lines.index('*Node,nset=BODY')+1
    for i,(x,y,z) in enumerate(box(.01,0.)):
        lines[first+i]=f'{11+i},{x},{y},{z+1.e-5+.001*x}'
    return checked('tilted',choose('\n'.join(lines)+'\n',method))


def warped(method):
    text=quiet(deck(moves=[(0.,-1.),(0.,0.),(0.,0.)], intervals=10))
    for n in [13,17]:
        text=text.replace(f'{n},0.01,0.01,',f'{n},0.003,0.01,')
    p=text.split('*Step,')
    p[2]=p[2].replace('RP,6,6,0.0','RP,6,6,10.0')
    return checked('trapezoid',choose('*Step,'.join(p),method))


def torque(f):
    return sum(x[0]*q[1]-x[1]*q[0] for i,q,x in zip(f['ExternalNodeId'],f['CSHEARF'],f['xyz']) if 10<i<90)


def travel(method, fine=False):
    text=crossing().replace('RP,1,1,0.2','RP,1,1,2000.0')
    if fine:
        text=text.replace('1e-07,1e-05','1e-08,1e-05')
    return checked('travel',choose(isothermal(text),method))


def spin(method, turns=1., count=1000):
    text=quiet(deck(True,moves=[(0.,-1.),(radius*math.tau*turns/1.e-5,0.)],intervals=10))
    text=text.replace('1e-07,1e-05',f'{1.e-5/count},1e-05')
    return checked('turn',choose(text,method))


def penalty(method, stiffness):
    src = shell_cycle()
    law=f'LINEAR\n{stiffness},\n*CONTACT DAMPING, DEFINITION=CRITICAL DAMPING FRACTION\n0.,'
    return checked('penalty',choose(src.replace('HARD',law),method))


def quadrant(method,dist,ratio=1.):
    lines = shell_cycle().splitlines()
    first=lines.index('*NODE, NSET=ALLN')+1
    for i,(x,y,_) in enumerate(box(5.,0.)[:4]):
        lines[first+i]=f'{i+1},{x},{y},0.'
    first=lines.index('*NODE, NSET=ALLN',first+4)+1
    # Bottom quadrant of the 16 mm radius hemisphere, nominal center height 2.25 mm.
    a=3.137858162*ratio
    b=3.079201436*ratio
    for i,(x,y) in enumerate(((0.,0.),(a,0.),(b,b),(0.,a))):
        z=18.25-math.sqrt(16.**2-x*x-y*y)
        lines[first+i]=f'{i+1},{x},{y},{z:.12g}'
    src=('\n'.join(lines)+'\n').replace('1., 5','1.2, 5').replace('3,3,-0.11',f'3,3,{-dist}')
    return checked('sector',choose(src,method))


def sector_reference(dist,ratio=1.):
    # Independent integral in material coordinates. The opposing plane is flat.
    # z = z0 + h(u+v) + c*u*v. Integrate only below the exact zero-pressure curve.
    import numpy as np
    a=3.137858162*ratio
    b=3.079201436*ratio
    h=16.-math.sqrt(16.**2-a**2)
    dz=16.-math.sqrt(16.**2-2.*b*b)
    c=dz-2.*h
    nz=1./math.sqrt(1.+.5*(dz/b)**2)
    depth=dist+1.2*nz-2.25
    t,w=np.polynomial.legendre.leggauss(12)
    t,w=(t+1.)/2.,w/2.
    k=.1*210000./1.2
    def jac(u,v):
        s=b-a
        x=s*v*(h+c*u)-(h+c*v)*(a+s*u)
        y=s*u*(h+c*v)-(h+c*u)*(a+s*v)
        z=a*(a+s*(u+v))
        return np.sqrt(x*x+y*y+z*z)
    def pressure(u,v):
        return k*(depth-h*(u+v)-c*u*v)/nz
    # Split at the intersection with v=1 so both inner bounds are smooth.
    umax = np.clip(depth/h, 0., 1.)
    cut = np.clip((depth-h)/(h+c), 0., umax)
    area = w[:,None]*w[None,:]
    direct = 0.
    for start, end in ((0., cut), (cut, umax)):
        u = start+(end-start)*t[:,None]
        vmax = np.clip((depth-h*u)/(h+c*u), 0., 1.)
        v = vmax*t[None,:]
        direct += np.sum(area*(end-start)*vmax*jac(u,v)*pressure(u,v))
    u,v=t[:,None],t[None,:]
    full=area*jac(u,v)*pressure(u,v)
    # The unilateral node test is applied after weighting all signed gaps.
    mortar=sum(max(0.,np.sum(full*i*j)) for i in (u,1.-u) for j in (v,1.-v))
    return nz*direct, nz*mortar


def check_corner(method):
    # Per-face vertical resultant, fixed lower plate. These cases keep the
    # integration domain either wholly closed or cut at two adjacent edges.
    for ratio, d in [(1.,1.04),(1.,1.08),(1.,1.2421875),(1.,1.27),(.5,1.2421875),(.25,1.08)]:
        f = quadrant(method, d, ratio)
        value = sum(v[2] for v in f[1,5]['CNORMF'][4:])
        exact = sector_reference(d, ratio)[methods.index(method)]
        close(value, exact, atol=1.e-7, rtol=1.e-4)
        print(method, 'corner size, travel, computed and reference Fz', ratio, d, value, exact)


def verify(method):
    for weight in ([0., .5, 1.] if method in methods else [0.]):
        f = rotate(method, weight=weight)
        for i in range(11):
            r = f[4, i]
            a = math.pi*i/10.
            cs, sn = math.cos(a), math.sin(a)
            for key, want in [('CNORMF', (4000.*sn, 0., 4000.*cs)),
                              ('CSHEARF', (-400.*cs, 0., 400.*sn))]:
                for value, target in zip(net(r, key), want):
                    close(value, target, 2.e-6)
            assert r['CFRICWORK']==[0.]
    for disk in (False, True):
        f = stretch(method, disk)
        area = .5*sides*math.sin(math.tau/sides)*radius**2 if disk else 4.*radius**2
        for i in range(1, 11):
            r = f[2, i]
            jac = (1.+.05*i)*(1.-.02*i)
            close(net(r,'CNORMF')[2], 1.e7*area*jac)
            assert max(math.hypot(*v) for v in r['CSHEARF']) < 1.e-7
            assert r['CFRICWORK']==[0.]
        close(net(f[3,10], 'CNORMF')[2], 1.2e7*area)

    f = edge(method)
    assert math.hypot(*f[1,5]['CSHEARF'][5]) > 1.
    assert max(f[1,10]['CPRESS']) == 0.
    steps = []
    for stiffness in (21000., 2100000.):
        p = penalty(method, stiffness)
        close(sum(v[2] for v in p[1,5]['CNORMF'][4:]), .04*stiffness)
        steps.append(p[1,10]['Increment'][0])
    assert steps[1] > steps[0]
    print(method, 'rigid tilt, finite stretch/shear, edge moment and automatic increments', steps)
    if method not in methods:
        return

    check_corner(method)
    f = tilted(method)
    for a, b in zip(f[1,10]['CPRESS'], f[2,0]['CPRESS']):
        close(a, b)
    close(net(f[2,10], 'CNORMF')[2], 1000. if method==methods[0] else 2000./9.)

    # Trapezoidal footprint. Torque = -kt * sin(angle) * polar moment of area.
    f = warped(method)
    initial = torque(f[2,10])
    close(initial, -1.e12*math.sin(.0001)*2.002833333333333e-8)
    for i in range(11):
        close(torque(f[3,i]), initial, 1.e-9)
        assert f[3,i]['CFRICWORK']==[0.]

    # Traverse several facets with a fixed overclosure. The exact dissipated
    # work is the Coulomb force times the sliding distance after elastic stick.
    errors = []
    for fine in (False, True):
        f = travel(method, fine)
        for i in range(1, 11):
            r = f[2,i]
            close(net(r,'CNORMF')[2], 4000.)
            close(net(r,'CSHEARF')[0], -1200.)
        target = 1200.*(.02-3.e-6)
        errors.append(abs(f[2,10]['CFRICWORK'][0]-target)/target)
    assert errors[1] < errors[0] and errors[1] < .001

    # Two revolutions of a rigid 16-sided tool. Use its polygonal area.
    f = spin(method, 2., 2000)
    load = 1.e7*.5*sides*radius**2*math.sin(math.tau/sides)
    for i in range(1, 11):
        r = f[2,i]
        close(net(r, 'CNORMF')[2], load)
        assert math.hypot(*net(r, 'CSHEARF')) < 1.e-6
        assert 0. < -torque(r) < .30*load*radius
        assert r['CFRICWORK'][0] > f[2,i-1]['CFRICWORK'][0]
    print(method, 'partial contact, trapezoid hold, slide work errors, spin torque and work',
          initial, errors, torque(r), r['CFRICWORK'][0])


if __name__=='__main__':
    for name in ('NODE TO SURFACE', *methods):
        verify(name)
