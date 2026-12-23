# Run with abaqus python from a verification directory.
import sys
import odbAccess
from abaqusConstants import DOUBLE_PRECISION
for name in sys.argv[1:]:
    db=odbAccess.openOdb(name+'.odb',readOnly=True)
    try:
        step=db.steps[list(db.steps.keys())[-1]]
        last=step.frames[-1]
        with open(name+'.time','w') as meta:
            print(last.incrementNumber, last.frameValue, step.totalTime+last.frameValue, file=meta)
        with open(name+'.frames','w') as meta:
            for f in step.frames:
                print(f.incrementNumber, f.frameValue, step.totalTime+f.frameValue, file=meta)
        with open(name+'.ref','w') as out:
            for f in step.frames:
                for k in ('NT11','TEMP','HFL','RFL11','S','RF','U'):
                    for v in f.fieldOutputs[k].values:
                        data=v.dataDouble if v.precision==DOUBLE_PRECISION else v.data
                        if not hasattr(data,'__len__'):
                            data=[data]
                        print(f.incrementNumber,k,v.nodeLabel or v.elementLabel,*map(float,data),file=out)
    finally:
        db.close()
