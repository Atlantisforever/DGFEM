#include "CCL12.h"

namespace DGFEM {

CCL12::CCL12(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "CCL12", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

