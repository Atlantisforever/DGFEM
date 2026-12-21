#include "C3D10H.h"
namespace DGFEM {

C3D10H::C3D10H(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : CoupledFieldElement(id, "C3D10H", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


