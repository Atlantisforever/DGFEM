#include "COHAX4P.h"

namespace DGFEM {

COHAX4P::COHAX4P(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "COHAX4P", nodeIds, dimension, Category::Cohesive, vtkType, numGauss) {}

} // namespace DGFEM

