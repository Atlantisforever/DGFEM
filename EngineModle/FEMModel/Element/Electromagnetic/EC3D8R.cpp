#include "EC3D8R.h"
namespace DGFEM {

EC3D8R::EC3D8R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ElectromagneticElement(id, "EC3D8R", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


