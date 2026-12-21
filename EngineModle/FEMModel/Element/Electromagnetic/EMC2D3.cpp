#include "EMC2D3.h"
namespace DGFEM {

EMC2D3::EMC2D3(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ElectromagneticElement(id, "EMC2D3", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


