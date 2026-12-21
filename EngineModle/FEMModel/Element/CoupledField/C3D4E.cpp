#include "C3D4E.h"
namespace DGFEM {

C3D4E::C3D4E(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : CoupledFieldElement(id, "C3D4E", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


