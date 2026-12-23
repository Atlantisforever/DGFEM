import os,sys
from pathlib import Path
dll=os.add_dll_directory(sys.argv[1])
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.util.numpy_support import vtk_to_numpy as arr
import numpy as np
root=Path(__file__).parent
def read(i):
    r=vtkUnstructuredGridReader();r.SetFileName(str(root/f'start_step1_{i}.vtk'))
    r.ReadAllScalarsOn();r.ReadAllVectorsOn();r.ReadAllFieldsOn();r.Update()
    g=r.GetOutput()
    assert g.GetNumberOfCells()==113634 and g.GetNumberOfPoints()==74235
    fields=g.GetPointData()
    def get(name):return arr(fields.GetArray(name)).copy()
    X=arr(g.GetPoints().GetData())*1e3
    conn=arr(g.GetCells().GetConnectivityArray()).copy()
    return X,get('CPRESS')*.001,get('CSHEAR')*.001,get('CSTRESS_VALID'),g.GetFieldData().GetArray('CFRICWORK').GetValue(0),conn,get('ExternalNodeId')
if __name__=='__main__':
    for i in [0,20]:
        X,P,S,B,W,C,ID=read(i)
        print(i,'nodes',X.shape,'conn',C[:16],C[-8:],len(C), 'ID1',np.where(ID==1)[0])
        for a,b in [(0,30906),(30906,61812),(61812,len(X))]:
            ids=np.arange(a,b)
            print('range',X[ids].min(0),X[ids].max(0))
            for mask in [B>0,P>1e-6]:
                q=ids[mask[ids]]
                if len(q): print('patch',len(q),X[q].min(0),X[q].max(0),P[q].max(),np.linalg.norm(S[q],axis=1).max())
        if i==20:
            q=np.where(P>1e-6)[0]
            print(np.column_stack([q[:9],X[q[:9]],P[q[:9]]]))
            q=np.where((P>1e-6)&(np.arange(len(X))>=61812))[0]
            print(np.column_stack([q[:9],X[q[:9]],P[q[:9]]]))
