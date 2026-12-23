"""Extract the reference fields from the five P46 G Abaqus/Explicit jobs."""
import csv
from pathlib import Path
import sys
from odbAccess import openOdb
from abaqusConstants import DOUBLE_PRECISION


def extract(tag):
    odb = openOdb(str(Path('ref_'+tag+'.odb').resolve()), readOnly=True)
    try:
        step = odb.steps['STEP1' if tag in ('spin','split','default') else 'COOL1']
        friction = []
        for region in step.historyRegions.values():
            if 'ALLFD' in region.historyOutputs:
                friction = region.historyOutputs['ALLFD'].data
        for i,frame in enumerate(step.frames):
            fields = frame.fieldOutputs
            key = 'NT11' if 'NT11' in fields else 'NT'
            for pt in fields[key].values:
                value = pt.dataDouble if pt.precision==DOUBLE_PRECISION else pt.data
                yield ['G_'+tag,i,frame.incrementNumber,frame.frameValue,pt.nodeLabel,float(value),
                       friction[i][0] if friction else '',friction[i][1] if friction else '']
    finally:
        odb.close()


if __name__=='__main__':
    with open(sys.argv[1],'w',newline='',encoding='ascii') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow('case frame inc time node NT11 work_time ALLFD'.split())
        for tag in ('cube','tet','spin','split','default'):
            rows = list(extract(tag))
            w.writerows(rows)
            print(tag,len(rows),rows[-1])
