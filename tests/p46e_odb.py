"""Run with abaqus python in the reference job directory."""
from odbAccess import openOdb
from abaqusConstants import DOUBLE_PRECISION
import json
from pathlib import Path
import sys

for name in sys.argv[1:]:
    odb=openOdb(name+'.odb',readOnly=True)
    try:
        result=[]
        for key in odb.steps.keys():
            st=odb.steps[key]
            for frame in st.frames:
                field={}
                for var in ('U','UR','V','VR','A','AR','NT11','RF','RM'):
                    if var not in frame.fieldOutputs: continue
                    field[var]={}
                    for val in frame.fieldOutputs[var].values:
                        raw=val.dataDouble if val.precision==DOUBLE_PRECISION else val.data
                        label=str(val.nodeLabel)
                        if len(odb.rootAssembly.instances)>1:
                            label=val.instance.name.upper()+'.'+label
                        if label in field[var]:
                            raise ValueError('duplicate output label '+label)
                        field[var][label]=list(map(float,raw)) if hasattr(raw,'__len__') else [float(raw)]
                result.append([key,frame.frameValue,field])
        Path(name+'.json').write_text(json.dumps(result))
    finally:
        odb.close()
