#include "CPEG4.h"

namespace DGFEM {

CPEG4::CPEG4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "CPEG4", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

