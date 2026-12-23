"""Track CPRESS support at selected stage J frames without changing the strict full-field checks."""
import argparse
import csv
from pathlib import Path

import numpy as np

import p46j_check as audit


def sample(root, prefix, step, index):
    path = root/f'{prefix}_step{step}_{index}.vtk'
    vtk = audit.read_frame(path)
    with np.load(root/'reference'/('s%d_%04d.npz' % (step,index))) as odb:
        inc = int(odb['inc'])
        audit.check(inc==index*audit.FREQ[step-1] and inc==vtk['Increment'][0] and
                    step==vtk['Step'][0] and index==vtk['StepFrame'][0], 'Wrong time')
        for pair in range(1,5):
            for i in ((pair-1)%2,2):
                labels,x,_ = odb['p%d_%d'%(pair,i)].T
                ix = labels.astype(int)-1+audit.NODE[i]
                audit.check(np.array_equal(vtk['ExternalNodeId'][ix],labels), 'Wrong nodes')
                y = vtk['CPRESS_PAIR_%d'%pair][ix]
                # A nonzero output may include transferred loads. Do not infer the geometric gap.
                a,b = x!=0., y!=0.
                k = np.argmax(abs(x-y))
                yield [step,index,inc,step-1+inc*audit.DT,pair,audit.NAMES[i],
                       a.sum(),b.sum(),(a&b).sum(),(a^b).sum(),((x*y)<0.).sum(),
                       int(labels[k]),x[k],y[k],abs(x[k]-y[k])]


def compare(root,prefix,output,early):
    audit.configure(root)
    frames = [(1,i) for i in range(51)]
    if not early:
        frames.extend([(1,100),(1,200)])
        frames.extend((2,i) for i in range(0,1001,100))
    with output.with_suffix('.tmp').open('w',newline='',encoding='utf8') as fp:
        writer = csv.writer(fp)
        writer.writerow(['step','frame','inc','t','pair','instance','odb_nonzero','vtk_nonzero',
                         'common','symmetric_difference','opposite_sign','worst_label','odb','vtk','max_diff'])
        for step,index in frames:
            results = list(sample(root,prefix,step,index))
            audit.check(len(results)==8,'Missing pair or side')
            writer.writerows(results)
    output.with_suffix('.tmp').replace(output)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('target',type=Path)
    parser.add_argument('--prefix',default='pair')
    parser.add_argument('--early',action='store_true')
    args = parser.parse_args()
    compare(args.root,args.prefix,args.target,args.early)
