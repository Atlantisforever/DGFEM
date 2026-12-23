"""Execute with abaqus python in an isolated directory containing the H jobs."""
import csv
from pathlib import Path
from odbAccess import openOdb
import numpy as np


def blocks(frame, key):
    if key not in frame.fieldOutputs:
        return []
    return [np.array(b.data, copy=True) for b in frame.fieldOutputs[key].bulkDataBlocks]


def extract(path, writer):
    db = openOdb(str(path.absolute()), readOnly=True)
    try:
        for sn, step in enumerate(db.steps.values(), 1):
            hist = step.historyRegions.values()[0].historyOutputs
            for f in step.frames:
                sf = blocks(f, 'EMSF')
                edt = blocks(f, 'EDT')
                if sf:
                    edt = edt[:len(sf)]   # Rigid bodies have no mechanical stability increment
                tm = blocks(f, 'NT11')
                cp = {}
                for key in f.fieldOutputs.keys():
                    if not key.startswith('CPRESS'):
                        continue
                    for b in f.fieldOutputs[key].bulkDataBlocks:
                        if b.data.size:
                            name = b.instance.name
                            cp[name] = max(cp.get(name,0.),float(b.data.max()))
                axis = 1 if path.stem == 'FSW_H' else 2
                row = [path.stem, sn, f.incrementNumber, f.frameValue,
                       sum(len(b) for b in sf), min((float(b.min()) for b in sf), default=1.),
                       max((float(b.max()) for b in sf), default=1.),
                       min((float(b.min()) for b in edt), default=0.),
                       max(float(b.max()) for b in tm), max(cp.values(), default=0.)]
                if path.stem=='FSW_H':
                    row.extend((max(cp['PLATE1-1'],cp['PLATE2-1']),cp['TOOL-1']))
                else:
                    row.extend(('',''))
                for k in ('RF', 'RM'):
                    b = blocks(f, k)
                    row.append(float(b[-1][-1,axis]) if b else '')
                for k in ('DMASS', 'ALLKE', 'ALLFD', 'ALLMW'):
                    pairs = hist[k].data if k in hist else []
                    values = [v for t,v in pairs if abs(t-f.frameValue)<1.e-6*step.timePeriod]
                    row.append(values[-1] if values else '')
                writer.writerow(row)
    finally:
        db.close()


if __name__ == '__main__':
    with open('p46h_reference.csv','w',newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow('job step inc time n minScale maxScale edt Tmax pressure plate tool RF RM DMASS ALLKE ALLFD ALLMW'.split())
        for p in sorted(Path('.').glob('h[0-9][0-9].odb'))+[Path('FSW_H.odb')]:
            extract(p,writer)
