"""P46 H. Generate isolated decks for both solvers from the E–G fixtures."""
from pathlib import Path
import sys

def generate(q):
    q.mkdir(parents=True, exist_ok=True)
    from p46g import cooling, rubbing

    def gen(name, speed=0.02, length=0.05, count=10000, v=0.0, tet=False, ctrl='number interval=4', enable=True):
        src = cooling(tet).replace('1.e6,0.25', '2.e11,0.25').replace('1.e-5,1.e-3', '1.e-7,1.e-5').replace('HFL,TEMP', 'HFL,TEMP,EMSF,EDT').replace('*End Step', '*Output,history,frequency=10\n*Energy Output\nALLKE,ALLMW,ALLIE\n*Incrementation Output\nDMASS,DT\n*End Step')
        if enable:
            src = src.replace('*Sfilm', f'*Variable Mass Scaling,type=ROLLING,feed rate={speed},extruded length={length},\ncross section nodes={count},{ctrl}\n*Sfilm')
        if v:
            src = src.replace('*Boundary\nALLN,1,3', '*Initial Conditions,type=VELOCITY\nALLN,1,' + str(v) + '\n*Boundary\nALLN,2,3')
        (q / (name + '.inp')).write_text(src)

    gen('h01')
    gen('h02', v=0.02)
    gen('h03', v=0.02, length=0.01, speed=0.02, count=10)
    gen('h04', enable=False)
    gen('h05', speed=0.01)
    gen('h06', count=100)
    gen('h07', length=0.01)
    gen('h08', tet=True)
    gen('h09', v=0.1)
    gen('h10', v=0.002)
    base = (q / 'h01.inp').read_text()

    def save(name, txt):
        if isinstance(name, int):
            name = 'h' + str(name)
        (q / (name + '.inp')).write_text(txt)

    for i, change in enumerate(('ALLN,1,.03\nALLN,2,.04', '1,1,.08', '1,1,.08\n2,1,-.08', '1,1,.16\n2,2,.16', 'ALLN,3,1.e-6'), 11):
        src = base.replace('*Boundary\nALLN,1,3', '*Initial Conditions,type=VELOCITY\n' + change)
        save('h' + str(i), src)
    src = base.replace('ALLN,1,3', 'ALLN,2,3').replace('*Variable', '*Boundary,type=VELOCITY\nALLN,1,1,.04\n*Variable')
    save('h16', src.replace('number interval=10', 'frequency=1'))
    save('h17', base.replace('*Variable', '*Bulk Viscosity\n0.,0.\n*Variable'))
    save('h18', base.replace('0.01,', '0.02,').replace('0.02,0.02', '0.02,0.01'))
    save('h19', (q / 'h08.inp').read_text().replace('3,.005,.008660254037844386,0.', '3,0.,.01,0.').replace('4,.005,.002886751345948129,.00816496580927726', '4,0.,0.,.01'))
    save('h20', rubbing(True, '1.,0.5').replace('*Contact Pair', '*Variable Mass Scaling,type=ROLLING,feed rate=0.02,extruded length=0.05,\ncross section nodes=10000,number interval=4\n*Contact Pair').replace('*Contact Output', '*Element Output\nEMSF,EDT\n*Contact Output'))
    save('h21', base.replace('cross section nodes=10000', 'cross section=10000').replace('*Variable', '*Bulk Viscosity\n.1,1.2\n*Variable'))
    save('h22', base.replace('2.e11', '2.e8').replace('10000,number', '1000000,number'))
    save('h23', base.replace('0.01,0.01,0.01', '0.012,0.01,0.01'))
    save('h24', base.replace('0.25', '0.3'))
    save('h25', src.replace('.04', '.001').replace('number interval=4', 'frequency=10'))
    save('h26', src.replace('ALLN,1,1,.04', 'ALLN,1,1,.12').replace('number interval=4', 'frequency=1'))
    base = (q / 'h01.inp').read_text()
    tet = (q / 'h19.inp').read_text()
    for i, pt in enumerate(['.01,0.,0.', '0.,.01,0.', '0.,0.,.01'], 27):
        save('h' + str(i), tet.replace(pt, pt.replace('.01', '.02')))
    save('h30', tet.replace('1,1,2,3,4', '1,2,1,4,3'))
    save('h31', tet.replace('1,1,2,3,4', '1,4,3,2,1'))
    save('h32', tet.replace('4,0.,0.,.01', '4,.003,.002,.01'))
    save('h33', tet.replace('4,0.,0.,.01', '4,0.,0.,.005'))
    save('h34', base.replace('*Variable', '*Boundary,type=velocity\nALLN,1,1,.04\n*Variable').replace('ALLN,1,3', 'ALLN,2,3').replace('number interval=10', 'frequency=1').replace('*Step,name=COOL1', '*Amplitude,name=sp\n0.,.1,1.e-5,1.\n*Step,name=COOL1').replace('type=velocity', 'type=velocity,amplitude=sp'))
    save('h35', (q / 'h20.inp').read_text().replace('cross section nodes=10000', 'cross section nodes=1000000').replace('1e-07', '1e-08').replace('1e-05', '1e-06'))
    save('h36', (q / 'h20.inp').read_text().replace('shear traction slope=1000000000000.0', '').replace('Friction,', 'Friction').replace('1000000000000.0,', '1.e9,'))
    save('h37', base.replace('1.e-7,1.e-5', '.0001,.002').replace('number interval=4', 'number interval=100'))
    save('h38', base.replace('1.e-7,1.e-5', '.0001,.002').replace('number interval=4', 'number interval=100').replace('100000.', '20.').replace('ALLN,1,3', 'ALLN,2,3').replace('*Variable', '*Boundary,type=velocity\nALLN,1,1,.001\n*Variable'))
    base = (q / 'h34.inp').read_text()
    for i, r in enumerate(['1.,1.e-5,.1', '0.,1.e-5,1.', '1.,1.e-5,3.', '1.,1.e-5,0.'], 39):
        save(i, base.replace('.1,1.e-5,1.', r))
    save(43, base.replace('1.e-7,1.e-5', '1.e-4,.01').replace('1.e-5,1.', '.01,1.'))
    save(44, base.replace('ALLN,1,1,.04', 'ALLN,1,1,2.'))
    tet = (q / 'h19.inp').read_text()
    save(45, tet.replace('.01,0.,0.', '.012,.004,.003').replace('3,0.,.01,0.', '3,.002,.011,-.001').replace('4,0.,0.,.01', '4,.003,-.004,.009'))
    save(46, tet.replace('1,1,2,3,4', '1,1,3,4,2').replace('3,0.,.01,0.', '3,.004,.018,0.'))
    save(47, (q / 'h02.inp').read_text().replace('ALLN,1,0.02', 'ALLN,1,1.'))
    save(48, (q / 'h01.inp').read_text().replace('1.e-7,1.e-5', '1.e-5,.001').replace('ALLN,1,3', 'ALLN,1,2\n1,3,3\n2,3,3\n3,3,3\n4,3,3').replace('*Variable', '*Boundary,type=VELOCITY\n5,3,3,-.02\n6,3,3,-.02\n7,3,3,-.02\n8,3,3,-.02\n*Variable').replace('number interval=10', 'frequency=1'))
    src = (q / 'h01.inp').read_text()
    step = '*Step' + src.split('*Step')[1].replace('COOL1', 'COOL2')
    save(49, src + step.replace('feed rate=0.02', 'feed rate=0.04'))
    save(50, src + step.replace('feed rate=0.02', 'feed rate=0.01'))
    save(51, (q / 'h19.inp').read_text().replace('2.e11,0.25', '2.e11,.3'))

    # Long run with actual feed ramping up or down.
    ramp = (q / 'h34.inp').read_text().replace('2.e11', '2.e8')
    ramp = ramp.replace('1.e-7,1.e-5', '5.e-5,.25').replace('length=0.05', 'length=0.001')
    ramp = ramp.replace('10000,number interval=4', '100,frequency=10')
    ramp = ramp.replace('field,frequency=1', 'field,number interval=50')
    for num, profile in enumerate(('.5,.1,1.', '1.,.1,.5', '0.,.1,1.'), 52):
        save(num, ramp.replace('.1,1.e-5,1.', profile))
    steady = (q / 'h52.inp').read_text()
    save(55, steady.replace('100,frequency=10', '100,frequency=1'))
    save(56, steady.replace('100,frequency=10', '10,frequency=10'))
    save(57, steady.replace('100,frequency=10', '100,number interval=100'))


def engineering(q, path):
    fsw = path.read_text(encoding='latin1').split('*End Step')[0] + '*End Step\n'
    fsw = '\n'.join((x for x in fsw.splitlines() if not x.startswith('**'))) + '\n'
    fsw = fsw.replace('0.0001, 1.\n', '0.0001, 0.002\n').replace('number interval=200', 'number interval=2').replace('EVF, HFL, LE, PE, PEEQ, PEEQVAVG, PEVAVG, S, SVAVG, TEMP', 'EMSF, EDT, TEMP')
    if '0.0001, 0.002' not in fsw or fsw.count('*Contact Pair') != 4 or 'EMSF, EDT, TEMP' not in fsw:
        raise ValueError('FSW source changed, check the shortened step before running')
    (q / 'FSW_H.inp').write_text(fsw)

if __name__ == '__main__':
    out = Path(sys.argv[1])
    generate(out)
    if len(sys.argv) > 2:
        engineering(out, Path(sys.argv[2]))
