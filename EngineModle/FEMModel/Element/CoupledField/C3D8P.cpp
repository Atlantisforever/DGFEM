#include "C3D8P.h"
namespace DGFEM {

C3D8P::C3D8P(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : CoupledFieldElement(id, "C3D8P", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


