#include "DC2D4.h"
namespace DGFEM {

DC2D4::DC2D4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ThermalElement(id, "DC2D4", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


