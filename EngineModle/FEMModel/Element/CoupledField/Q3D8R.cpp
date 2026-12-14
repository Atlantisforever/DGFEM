#include "Q3D8R.h"

namespace DGFEM {

Q3D8R::Q3D8R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "Q3D8R", nodeIds, dimension, Category::Coupled, vtkType, numGauss, true) {}

} // namespace DGFEM

