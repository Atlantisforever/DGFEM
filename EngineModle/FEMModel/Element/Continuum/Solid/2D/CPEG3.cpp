#include "CPEG3.h"

namespace DGFEM {

CPEG3::CPEG3(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "CPEG3", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

