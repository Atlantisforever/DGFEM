#include "EMC3D8.h"
namespace DGFEM {

EMC3D8::EMC3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ElectromagneticElement(id, "EMC3D8", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


