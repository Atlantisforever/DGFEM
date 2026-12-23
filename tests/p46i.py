"""P46 I. Generate reduced reference problems without changing the original FSW deck."""
from pathlib import Path
import re
import sys
import p46e
import p46g


def drive():
    deck = dict(p46e.cases())['E15']
    return deck.replace('interval=5', 'interval=200', 1).replace('interval=5', 'interval=1000')


def engineering(path):
    src = Path(path).read_text(encoding='latin1')
    src = '\n'.join(x for x in src.splitlines() if not x.startswith('**')) + '\n'
    src = re.sub(r'(?im)^\*Amplitude, name=Amp-1\n[^\n]+', '*Amplitude, name=Amp-1\n0.,0.,0.001,1.e-5', src)
    for t, n in [(1,200), (7,1000)]:
        src = src.replace(f'0.0001, {t}.\n', '0.0001, 0.002\n')
        src = src.replace(f'number interval={n}\n', 'number interval=2\n')
    src = src.replace('EVF, HFL, LE, PE, PEEQ, PEEQVAVG, PEVAVG, S, SVAVG, TEMP', 'HFL, PEEQ, S, TEMP, EMSF, EDT')
    for key, count in [('0.0001, 0.002',2),('0.001,1.e-5',1),('*Contact Pair',4),
                       ('HFL, PEEQ, S, TEMP',2),('number interval=2\n',2)]:
        if src.count(key) != count:
            raise ValueError('Review FSW source before shortening: '+key)
    return src


def rubbing(split=True, spin=100.):
    src = p46g.rubbing(True,'1.,0.5').replace('RP,6,6,100.0', f'RP,6,6,{spin}')
    src = src.replace('number interval=10', 'number interval=20')
    if not split:
        return src
    return (src.replace('1e-07,1e-05','1e-07,5.e-6').replace('interval=20','interval=10') +
            '*Step,name=SLIDE,nlgeom=YES\n*Dynamic Temperature-Displacement,Explicit,Direct User Control\n'
            '1e-07,5.e-6\n*End Step\n')


def strain(split=True, ramp=False):
    src = Path(__file__).with_name('jc_c3d8rt.inp').read_text()
    src = src.replace('JC coupled brick smoke\n','').replace('NT,U','NT,U,RF,RFL')
    src = src.replace('*Boundary,type=VELOCITY','*Boundary\n1,11,11,20.\n*Boundary,type=VELOCITY')
    src = src.replace('0.0001,0.001','0.0001,0.002').replace('number interval=10','number interval=20')
    part = ''
    if ramp:
        src = src.replace('*Step,name=LOAD','*Amplitude,name=SHIFT\n0.,0.,0.002,0.002\n*Step,name=LOAD')
        src = src.replace('2,1,1,1.0','*Boundary,amplitude=SHIFT\n2,1,1,1.0')
        part = '*Boundary' + src.split('*Boundary')[-1].split('*Output')[0]
    if not split:
        return src
    return (src.replace('0.0001,0.002','0.0001,0.001').replace('interval=20','interval=10') +
            '*Step,name=CONTINUE,nlgeom=YES\n*Dynamic Temperature-Displacement,Explicit,Direct User Control\n'
            '0.0001,0.001\n*Bulk Viscosity\n0.,0.\n' + part + '*End Step\n')


def restart_cell(tet):
    """One free axial mode. Rolling mass changes at the second step boundary."""
    base = strain().split('*Bulk Viscosity')[0]
    nodes, fixed, force = '2,3,6,7', '1,1\n4,1\n5,1\n8,1\n', '-100.'
    if tet:
        nodes, fixed, force = '2', '1,1\n4,1\n5,1\n', '-1.'
        base = base.replace('C3D8RT','C3D4T').replace('1,1,2,3,4,5,6,7,8','1,1,2,4,5')
        base = re.sub(r'(?m)^[3678],.*\n','',base)
    base = base.split('*Step,')[0] + '*Nset,nset=ENDN\n' + nodes + '\n'
    for name in ('LOAD','FOLLOW'):
        base += (f'*Step,name={name},nlgeom=YES\n'
                 '*Dynamic Temperature-Displacement,Explicit,Direct User Control\n'
                 '0.0001,0.002\n*Bulk Viscosity\n0.06,0.\n'
                 '*Variable Mass Scaling, type=rolling,feed rate=0.02,extruded length=1.,'
                 'cross section=10000,number interval=20\n')
        if name=='LOAD':
            base += '*Boundary\nALL,2,3\n'+fixed+'*Cload\nENDN,1,'+force+'\n'
        base += '*Output,field,frequency=1\n*Node Output\nU,V,A,RF,NT\n*Element Output\nS,EMSF,TEMP\n*End Step\n'
    return base


def decks(fsw=None):
    yield 'I01',rubbing()
    yield 'I02',strain()
    yield 'I03',strain(ramp=True)
    yield 'I04',rubbing(spin=1.)
    # 改动后一步的速度或时间增量，单独观察停转、卸载及反向滑移。
    for i,(spin,omega,dt) in enumerate([(1.,1.,5e-8),(1.,-1.,1e-7),(100.,100.,5e-8),
            (100.,0.,1e-7),(100.,-100.,1e-7),(1.,0.,1e-7),(1.,2.,1e-7),(100.,100.,2e-7)],5):
        a,b = rubbing(spin=spin).split('*Step,name=SLIDE')
        b = b.replace('1e-07,5.e-6',str(dt)+',5.e-6\n*Boundary,type=VELOCITY\nRP,6,6,'+str(omega))
        b = b.replace('*End Step','*Output,field,number interval='+str(round(5.e-6/dt))+
                      '\n*Node Output\nU,V,A,RF,NT,RFL\n*Contact Output,cpset=PAIR\nCSTRESS,CFORCE\n'
                      '*Output,history,frequency=1\n*Energy Output\nALLFD\n*End Step')
        yield f'I{i:02}', a+'*Step,name=SLIDE'+b
    for index,spin in [(13,0.),(14,100.)]:
        text = rubbing(spin=spin).replace('5.e-6','1.e-6')
        text = text.replace('1e-07,1.e-6\n*End Step','1e-07,1.e-6\n*Boundary,type=VELOCITY\nRP,3,3,3.\n*End Step')
        yield f'I{index}',text
    if fsw:
        yield 'FSW_I',engineering(fsw)


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True, exist_ok=True)
    for name, text in decks(sys.argv[2] if len(sys.argv)>2 else None):
        with (dest/(name+'.inp')).open('x',encoding='ascii') as out:
            out.write(text)
