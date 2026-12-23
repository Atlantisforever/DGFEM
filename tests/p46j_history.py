"""Prepare and validate an independent ODB whose energy sampling matches every field frame."""
import argparse
from pathlib import Path
import shutil

import numpy as np

import p46j_check as audit


def sample_deck(base):
    key = b'*Output, history, variable=PRESELECT'
    audit.check(base.count(key)==2, 'Expected the two original history requests')
    pre,post = base.rsplit(key,1)
    return pre+key+b', frequency=70'+post


def verify(root,other):
    deck = (root/'FSW_quick_abaqus.inp').read_bytes()
    audit.check((other/'sample.inp').read_bytes()==sample_deck(deck),'The physical input changed')
    orig = audit.load_energy(root,original=True)
    extra = audit.load_energy(other,original=True)
    audit.check(len(orig)==402 and len(extra)==1202,'Incomplete history')
    common = orig.keys() & extra.keys()
    audit.check(len(common)>=201 and all(orig[k]==extra[k] for k in common),
                'Energy history changed at common increments')
    paths = ['mesh.npz']
    for step,count in enumerate(audit.COUNTS,1):
        for j in range(count):
            audit.check((step,j*audit.FREQ[step-1]) in extra,'Missing energy history')
            paths.append('s%d_%04d.npz'%(step,j))
    for name in paths:
        with np.load(root/'reference'/name) as ref, np.load(other/'reference'/name) as test:
            audit.check(set(ref.files)==set(test.files),'Different fields in '+name)
            for k in ref.files:
                audit.check(np.array_equal(ref[k],test[k]),'Different field '+name+' '+k)
    shutil.copyfile(other/'reference/energy.csv',root/'reference/matched_energy.csv')
    print(len(paths)-1,'identical field frames;',len(common),'identical energy records;',len(extra),'paired')


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('other',type=Path)
    p.add_argument('--prepare',action='store_true')
    args = p.parse_args()
    if args.prepare:
        args.other.mkdir(parents=True,exist_ok=True)
        with (args.other/'sample.inp').open('xb') as out:
            out.write(sample_deck((args.root/'FSW_quick_abaqus.inp').read_bytes()))
    else:
        verify(args.root,args.other)
