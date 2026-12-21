#include "CCL24.h"

namespace DGFEM {

CCL24::CCL24(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "CCL24", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

