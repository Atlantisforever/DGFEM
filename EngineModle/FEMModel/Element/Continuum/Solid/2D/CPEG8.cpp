#include "CPEG8.h"

namespace DGFEM {

CPEG8::CPEG8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "CPEG8", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

