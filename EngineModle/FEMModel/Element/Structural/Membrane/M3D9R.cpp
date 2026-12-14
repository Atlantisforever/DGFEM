#include "M3D9R.h"

namespace DGFEM {

M3D9R::M3D9R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "M3D9R", nodeIds, dimension, Category::Structural, vtkType, numGauss, true) {}

} // namespace DGFEM

