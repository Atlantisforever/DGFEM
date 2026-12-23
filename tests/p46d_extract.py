"""Run via abaqus python in the verification directory."""
import csv
import re
import odbAccess
from abaqusConstants import DOUBLE_PRECISION

odb=odbAccess.openOdb("jc_paths.odb",readOnly=True)
try:
    with open("abaqus.csv","w",newline="") as out:
        wr=csv.writer(out)
        for j,step in enumerate(odb.steps.values()):
            if len(step.frames)!=11:
                raise RuntimeError("missing increment")
            for key,region in step.historyRegions.items():
                if "MISES" not in region.historyOutputs:
                    continue
                label=int(re.search(r"\.(\d+) Int Point 1$",key).group(1))
                data=region.historyOutputs["MISES"].data
                for n,(time,value) in enumerate(data):
                    if n==0:
                        continue
                    if abs(time-n*.0001)>1.e-9:
                        raise ValueError("mismatched history time")
                    wr.writerow([10*j+n,"Mises",label,float(value)])
            for frame in step.frames:
                if frame.incrementNumber==0:
                    continue
                for key in ("S","PEEQ","PE","YIELDS","PENER","NT11","TEMP","U","HFL"):
                    for val in frame.fieldOutputs[key].values:
                        value=val.dataDouble if val.precision==DOUBLE_PRECISION else val.data
                        label=val.nodeLabel if key in ("NT11","U") else val.elementLabel
                        wr.writerow([10*j+frame.incrementNumber,key,label]+
                                    (list(map(float,value)) if hasattr(value,'__len__') else [float(value)]))
finally:
    odb.close()
