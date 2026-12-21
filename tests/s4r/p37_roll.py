"""Generate prescribed cylindrical bending tests for S4R, mm-N-s-tonne."""
from pathlib import Path
from math import sin, cos, radians
from generate_cases import make_deck


def roll(nx, degrees):
    length, duration = 120., .0004
    name = f'roll_{nx}_{degrees}'
    deck, _ = make_deck(name, 'section_bend', True, nx, 1, length, 5.)
    lines = [deck.split('*AMPLITUDE')[0]]
    bc = []
    for i in range(nx + 1):
        # Exact arc x = s*sin(a)/a, z = s*(1-cos(a))/a. Global Y rotation is -a.
        s = length*i/nx
        rate = radians(degrees)*i/nx/duration
        for dof in (1, 3, 5):
            amp = f'V{i}D{dof}'
            lines.append('*AMPLITUDE, NAME=' + amp)
            for j in range(257):
                t = duration*j/256
                a = t*rate
                if dof == 1:
                    v = s*rate*(a*cos(a)-sin(a))/a**2 if a else 0.
                elif dof == 3:
                    v = s*rate*(a*sin(a)+cos(a)-1)/a**2 if a else s*rate/2
                else:
                    v = -rate
                lines.append(f'{t:.15g}, {v:.15g}')
            bc.append('*BOUNDARY, TYPE=VELOCITY, AMPLITUDE='+amp)
            for node in (i+1, i+nx+2):
                bc.append(f'N{node}, {dof}, {dof}, 1.')
    lines.extend(['*STEP, NAME=ROLL, NLGEOM=YES', '*DYNAMIC, EXPLICIT', f', {duration}', *bc,
                  '*OUTPUT, FIELD, NUMBER INTERVAL=10', '*NODE OUTPUT', 'U',
                  '*ELEMENT OUTPUT, ALLSECTIONPTS', 'S, PEEQ', '*END STEP'])
    Path(name+'.inp').write_text('\n'.join(lines)+'\n',encoding='ascii')


if __name__ == '__main__':
    for size, angle in [(12,90),(12,180),(12,330),(24,330),(48,330)]:
        roll(size, angle)
