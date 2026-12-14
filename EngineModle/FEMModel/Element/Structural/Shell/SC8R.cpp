#include "SC8R.h"

namespace DGFEM {

SC8R::SC8R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "SC8R", nodeIds, dimension, Category::Shell, vtkType, numGauss, true) {}

} // namespace DGFEM

