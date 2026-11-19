#include "CPE4H.h"
namespace DGFEM {

CPE4H::CPE4H(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : CoupledFieldElement(id, "CPE4H", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


