"""Extract matching raw history and field samples with Abaqus Python 2026."""
import csv
import math
from pathlib import Path
import sys
from odbAccess import openOdb
from abaqusConstants import DOUBLE_PRECISION
from p46f import cases


def data(value):
    if value.precision == DOUBLE_PRECISION:
        return value.dataDouble
    return value.data


def rows(name, path):
    odb = openOdb(str(path),readOnly=True)
    try:
        for num, step in enumerate(odb.steps.values(),1):
            work = step.historyRegions['Assembly Assembly-1'].historyOutputs['ALLFD'].data
            assert len(work) == len(step.frames) == 11
            for i,f in enumerate(step.frames):
                t, energy = work[i]
                assert abs(t-i*1.e-6)<1.e-11 and abs(f.frameValue-f.incrementNumber*1.e-7)<1.e-11
                fields = f.fieldOutputs
                force, moment = (next(data(v) for v in fields[k].values if v.nodeLabel==90)
                                 for k in ('RF','RM'))
                press = fields['CPRESS   TIP/WORK'].values
                shear = fields['CSHEARF  TIP/WORK'].values
                yield [name,num,f.incrementNumber,f.frameValue,i*10,t,-float(force[2]),float(force[0]),float(moment[2]),
                       max(float(data(v)) for v in press),
                       sum(math.hypot(*data(v)) for v in shear),energy]
    finally:
        odb.close()


if __name__ == '__main__':
    folder = Path(sys.argv[1]).resolve()
    with open(sys.argv[2],'w',newline='',encoding='ascii') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow('case step field_inc field_time history_inc history_time Fn Fx Mz CPRESSmax Ft ALLFD'.split())
        for name,text in cases():
            assert (folder/(name+'.inp')).read_text() == text
            writer.writerows(rows(name,folder/(name+'.odb')))
