"""100 isolated S4R loading paths. Each batch shares a clock in Abaqus, no shared nodes."""
from pathlib import Path
from generate_cases import make_deck


def case(group, i):
    name = f'{group}{i:02d}'
    nx = 1 if group != 'flex' else (4, 8, 12, 16)[i//5]
    ny = 1 if nx == 1 else 2
    mode = dict(pull='pull', squeeze='pull', shear='shear', cycle='reverse', flex='bend')[group]
    deck, _ = make_deck(name, mode, True, nx, ny, 10. if nx==1 else 24., 10. if nx==1 else 6.)
    if nx == 1:
        factor = dict(pull=1.5, squeeze=-.65, shear=2., cycle=1.)[group]
        speed = 10.*factor*(i+1)/20/(.00005*(.4375 if group=='cycle' else .75))
        deck = deck.replace('16000.0',f'{speed:.12g}').replace(', , 2e-9','')
    else:
        deck = deck.replace('RIGHT, 3, -4',f'RIGHT, 3, -{(i%5+1)*3}')
    deck = deck.replace('NUMBER INTERVAL=10','NUMBER INTERVAL=2')
    deck = deck.replace('S, PEEQ','S, LE, PEEQ')
    for item in ['PANEL','SHELL-1','ALLN','LEFT','RIGHT','BOTTOM','TOP','RAMP']:
        deck = deck.replace(item,name.upper()+item)
    Path(name+'.inp').write_text(deck, encoding='ascii')
    return deck


def batch(group):
    decks = [case(group,i) for i in range(20)]
    def block(start,end):
        return ''.join(start+d.split(start,1)[1].split(end,1)[0] for d in decks)
    first = decks[0]
    rest = first.split('*END ASSEMBLY')[1]
    before = rest.split('*BOUNDARY')[0]
    step = '*STEP,' + first.split('*STEP,')[1].split('*BULK VISCOSITY')[0]
    loads = ''.join(d.split('*BULK VISCOSITY\n0., 0.\n')[1].split('*OUTPUT')[0] for d in decks)
    deck = ('*HEADING\nS4R independent patches\n'+block('*PART,','*ASSEMBLY')+
            '*ASSEMBLY, NAME=ASM\n'+block('*INSTANCE,','*END ASSEMBLY')+'*END ASSEMBLY'+before+
            block('*BOUNDARY\n','*AMPLITUDE')+block('*AMPLITUDE,','*STEP,')+
            step+'*BULK VISCOSITY\n0., 0.\n'+loads+'*OUTPUT'+first.split('*OUTPUT')[1])
    Path(group+'.inp').write_text(deck, encoding='ascii')


if __name__ == '__main__':
    for group in ['pull','squeeze','shear','cycle','flex']:
        batch(group)
