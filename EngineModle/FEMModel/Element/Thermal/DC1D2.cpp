#include "DC1D2.h"
namespace DGFEM {

DC1D2::DC1D2(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ThermalElement(id, "DC1D2", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


