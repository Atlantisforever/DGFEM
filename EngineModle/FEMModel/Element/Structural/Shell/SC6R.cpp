#include "SC6R.h"

namespace DGFEM {

SC6R::SC6R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "SC6R", nodeIds, dimension, Category::Shell, vtkType, numGauss, true) {}

} // namespace DGFEM

