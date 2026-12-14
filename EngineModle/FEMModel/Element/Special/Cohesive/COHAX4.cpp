#include "COHAX4.h"

namespace DGFEM {

COHAX4::COHAX4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "COHAX4", nodeIds, dimension, Category::Cohesive, vtkType, numGauss) {}

} // namespace DGFEM

