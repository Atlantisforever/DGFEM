"""Surface contact tests using DGFEM INP -> explicit solve -> VTK. No persistent work files."""
import math
from pathlib import Path
import re
import sys

from p46f import box, cases, crossing, deck, isothermal
from p46f_check import close, measure
from p46e_vtk import solve

methods = ('SURFACE TO SURFACE', 'MORTAR')


def choose(text, method):
    return re.sub(r'(?im)^\*contact pair,', '*Contact Pair,type='+method+',', text)


def quiet(text):
    return text.replace('*Initial Conditions',
                        '*Contact Damping,definition=CRITICAL DAMPING FRACTION\n0.,\n*Initial Conditions')


def patch(tilted=False, weight=.5):
    """Cross two rectangles with no corner inside, or make gap = .001 x at full stroke."""
    text = quiet(deck(law=None, weight=weight, moves=[(0., -1.)], intervals=2))
    lines = text.splitlines()
    for start, name, size in [(1, 'BASE', .03), (11, 'BODY', .01)]:
        first = lines.index('*Node,nset='+name)+1
        for j, (x, y, z) in enumerate(box(size, -.01 if start == 1 else 0.)):
            if tilted:
                if start == 11:
                    z += 1.e-5+.001*x
            elif start == 1:
                y /= 6
            else:
                x /= 2
                y *= 3
            lines[first+j] = f'{start+j},{x},{y},{z}'
    return '\n'.join(lines)+'\n'


def refined(n):
    """Refine only the long axis of the lower surface. The tool is unchanged."""
    src = patch(tilted=True, weight=1.)
    if n>24:
        src = src.replace('1e-07,1e-05', f'{1.e-7*24/n},1e-05')
    lines = ['*Node,nset=BASE']
    elems = ['*Element,type=C3D8RT,elset=PLATE']
    def label(i, j, k):
        return 101+i+(n+1)*(j+2*k)
    for k in range(2):
        for j in range(2):
            for i in range(n+1):
                x = .06*(i/n-.5)
                lines.append(f'{label(i,j,k)},{x:.15g},{.06*j-.03},{.01*(k-1)}')
    for i in range(n):
        ids = [label(i+a,b,c) for c in (0,1) for a,b in ((0,0),(1,0),(1,1),(0,1))]
        elems.append(','.join(map(str,[101+i]+ids)))
    return (src[:src.index('*Node,nset=BASE')]+'\n'.join(lines)+'\n'+
            src[src.index('*Node,nset=BODY'):src.index('*Element,type=C3D8RT,elset=PLATE')]+
            '\n'.join(elems)+'\n'+src[src.index('*Element,elset=TOOL'):])


def verify(exe, method):
    def run(name, text):
        return solve(exe, name, choose(text, method))

    for weight in [0., .5, 1.]:
        f = run('crossed', patch(weight=weight))
        close(measure(f[1, 0])[0], 0.)
        close(measure(f[1, 2])[0], 1.e12*1.e-5*.01**2)
    # Direct integration closes the left half. With the wide plate secondary,
    # the left two lumped multiplier nodes have depth .001*.01**2/(3*.03).
    f = run('inclined', patch(tilted=True, weight=1.))
    direct = method == methods[0]
    force = .5*1.e12*.001*.01**2*.02 if direct else 1.e12*.001*.01**2/.09*.0002
    close(measure(f[1, 2])[0], force)
    close(measure(f[1, 0])[0], 0.)
    print(method, 'crossed and inclined patches passed, inclined Fn', force)
    # On a uniform strip mesh the outer boundary node carries h/2 instead
    # of h. Its lumped gap differs from the exact edge value by h/3.
    for n in (6, 12, 24, 48, 96, 192):
        f = run('refined', refined(n))
        load = measure(f[1, 2])[0]
        close(load, 1000. if direct else 1000.*(1.-12./(n*n)))
        print(method, n, 'plate strips, Fn', round(load, 6))

    # Uniform pressure does not depend on the size of the supporting face.
    for width in [.015, .03, .06]:
        f = run('flat', isothermal(quiet(deck(width=width, intervals=2))))
        for frame in f.values():
            measure(frame)  # action/reaction, moment balance and RP force
        end = measure(f[2, 2])
        close(end[0], 4000.)
        close(end[1], 1200.)
        close(end[3], 1.e7)
        close(end[5], 1200.*7.e-6)
        close(measure(f[2, 0])[5], measure(f[1, 2])[5])
    # One tool covers several support faces and moves across their common edges.
    f = run('cross', crossing())
    for j in range(11):
        m = measure(f[2, j])
        close(m[0], 4000.)
        close(m[1], 80.*j)
        close(m[5], 0.)

    moves = [(0., -1.), (.1, 0.), (.1, 0.), (1., 0.), (-1., 0.), (0., 1.5), (0., -.75)]
    f = run('cycle', isothermal(quiet(deck(moves=moves, intervals=2))))
    for j, fx in enumerate([0., 400., 800., 1200., -1200., 0., 0.], 1):
        close(measure(f[j, 2])[1], fx)
        if j > 1:
            close(measure(f[j, 0])[1], measure(f[j-1, 2])[1])
            close(measure(f[j, 0])[5], measure(f[j-1, 2])[5])
    close(measure(f[6, 2])[0], 0.)
    close(measure(f[7, 2])[0], 1000.)
    f = run('hot', isothermal(quiet(deck(temps=(100., 200.), intervals=2))))
    close(measure(f[2, 2])[1], 4000.*.27)

    # Co-rotation must not create artificial slip. Both bodies rotate about the same axis.
    text = deck(moves=[(0., -1.), (0., 0.)], intervals=2)
    text = text.replace('*Node,nset=RP', '*Node,nset=SUPPORT\n91,0.,0.,0.\n*Node,nset=RP')
    text = text.replace('*Material,', '*Rigid Body,ref node=SUPPORT,elset=PLATE\n*Material,')
    text = text.replace('BASE,1,3', 'SUPPORT,1,5').replace('RP,6,6,0.0', 'RP,6,6,0.0\nSUPPORT,6,6,0.', 1)
    text = text.replace('RP,6,6,0.0\n*Output', 'RP,6,6,10000.\nSUPPORT,6,6,10000.\n*Output')
    f = run('common', text)
    assert abs(f[2, 2]['U'][8][0]) > .001
    for frame in f.values():
        assert max(math.hypot(*v) for v in frame['CSHEARF']) < 1.e-7
        assert frame['CFRICWORK'] == [0.]

    # C3D4T fan area = n R^2 sin(2 pi/n) / 2.
    f = run('disk', quiet(deck(True, intervals=2)))
    m = measure(f[2, 2])
    close(m[0], 1.e7*8*.01**2*math.sin(math.pi/8))
    assert 0. < m[2] < .30*m[0]*.01
    assert m[5] > 0.
    for name, src in cases():
        frames = run(name, src)
        losses = [measure(frames[k])[5] for k in sorted(frames)]
        assert len(losses) == 11*src.count('*Step,')
        assert losses == sorted(losses) and losses[-1] > 0.
    print(method, 'nonmatching mesh, friction, detachment, co-rotation and eight P46F runs passed')

    # HARD uses 0.1 E / thickness. Two half-thickness offsets set the gap.
    shell = Path(__file__).parent.joinpath('s4r/contact_cycle.inp').read_text(encoding='ascii')
    f = run('shell', shell)
    for frame in f.values():
        load = 21000.*max(0., -frame['U'][4][2]-.1)
        for j, v in enumerate(frame['CNORMF']):
            close(v[2], -load if j < 4 else load)
            close(frame['CPRESS'][j], load/4. if j < 4 else load)
    close(max(f[1, 5]['CPRESS']), 210.)
    close(max(f[1, 10]['CPRESS']), 0.)
    # A diagonal split of a square shell must not change its pressure slope.
    sys.path.insert(0, str(Path(__file__).parent.joinpath('s4r').resolve()))
    try:
        from contact_geometry import case
    finally:
        sys.path.pop(0)
    for lower in ('S4R', 'S3', 'S3R', 'C3D8R'):
        for upper in ('S4R', 'S3R', 'C3D8R'):
            f = run('mixed', case(shell, lower, upper))
            n = 8 if lower=='C3D8R' else 4
            length = 4. if n==8 else 2. if upper=='C3D8R' else 1.
            close(sum(v[2] for v in f[1, 5]['CNORMF'][n:]), 840./length)
            close(max(f[1, 10]['CPRESS']), 0.)
    print(method, 'S4R cycle and twelve shell/solid contact pairs passed')

    # Prescribed rim motion on the deformable hemisphere. Retain contact
    # outputs only, since the thermal reader expects unique array names.
    src = Path(__file__).parent.joinpath('s4r/s4r_hemisphere_plate_contact.inp').read_text(encoding='ascii')
    src = src.replace('0., 0., 0.012, 1.', '0., 0., 0.00025, 1.')
    src = src.replace('\n, 0.012\n', '\n, 0.00025\n').replace('NUMBER INTERVAL=40', 'NUMBER INTERVAL=5')
    src = src.replace('UPPER-1.RIM, 3, 3, -12.', 'UPPER-1.RIM, 3, 3, -1.6')
    src = src.replace('*ELEMENT OUTPUT, ALLSECTIONPTS\nS, PEEQ\n', '')
    fs = run('curved', src)
    peak = 0.
    for frame in fs.values():
        peak = max(peak, max(frame['CPRESS']))
        for k in range(3):
            a, b = (k+1)%3, (k+2)%3
            forces = frame['CNORMF']
            close(sum(v[k] for v in forces), 0.)
            close(sum(x[a]*v[b]-x[b]*v[a] for x, v in zip(frame['xyz'], forces)), 0.)
    assert peak>0. and max(fs[1, 0]['CPRESS'])==0.
    print(method, 'curved shell, peak sampled pressure (MPa)', peak)


def engineering(exe, path):
    """Four original pairs vs. two extra pin-to-top pairs in disposable short decks."""
    text = path.read_text(encoding='latin1').split('*End Step')[0]+'*End Step\n'
    text = '\n'.join(line for line in text.splitlines() if not line.startswith('**'))+'\n'
    text = re.sub(r'(?im)^\*(Gap Heat Generation|Sfilm|Variable Mass Scaling).*\n[^\n]*\n', '', text)
    text = text.replace('0.0001, 1.\n', '1e-8,2e-7\n').replace('number interval=200', 'number interval=2')
    assert text.count('*Contact Pair') == 4 and text.count('1e-8,2e-7') == 1
    extra = ''
    for n in [5, 6]:
        extra += ('*Contact Pair,interaction=IntProp-2,mechanical constraint=PENALTY,'
                  f'cpset=Tip-{n}\nmas, Surf-{n}\n')
    for method in methods:
        for add in [False, True]:
            src = text.replace('*Restart', extra+'*Restart') if add else text
            f = solve(exe, 'fsw_area', choose(src, method))
            assert len(f)==3 and max(f[1, 0]['CPRESS'])==0.
            end = f[1, 2]
            assert len(end['xyz'])==74235 and end['Increment']==[20]
            p = max(end['CPRESS'])
            shear = max(math.hypot(*v) for v in end['CSHEAR'])
            work = end['CFRICWORK'][0]
            if add:
                assert p>0. and shear>0. and work>f[1, 1]['CFRICWORK'][0]>0.
            else:
                assert p==shear==work==0.
            print(method, src.count('*Contact Pair'), 'pairs, Pa, Pa, J', p, shear, work)


if __name__ == '__main__':
    binary = Path(sys.argv[1]).resolve()
    example = Path(__file__).with_name('contact_area.inp').read_text(encoding='ascii')
    frames = solve(binary, 'contact_area', example)
    assert len(frames)==21
    end = frames[1, 20]
    for node, expected in [(90, 1000.), (190, 2000./9.)]:
        close(-end['RF'][end['ExternalNodeId'].index(node)][2], expected)
    print('Two independent methods in one deck, 21 frames passed')
    for name in methods:
        verify(binary, name)
    base = patch()
    for text in [base, choose(base, 'NODE TO SURFACE')]:
        close(measure(solve(binary, 'node', text)[1, 2])[0], 0.)
    try:
        solve(binary, 'bad', choose(base, 'UNKNOWN'))
    except RuntimeError as exc:
        assert 'unsupported *CONTACT PAIR TYPE' in str(exc)
    else:
        raise AssertionError('invalid contact type silently accepted')
    if len(sys.argv)>2:
        engineering(binary, Path(sys.argv[2]))
