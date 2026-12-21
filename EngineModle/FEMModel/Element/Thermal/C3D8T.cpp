#include "C3D8T.h"
namespace DGFEM {

C3D8T::C3D8T(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ThermalElement(id, "C3D8T", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


