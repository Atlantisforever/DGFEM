#include "CAX4RT.h"
namespace DGFEM {

CAX4RT::CAX4RT(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : ThermalElement(id, "CAX4RT", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


