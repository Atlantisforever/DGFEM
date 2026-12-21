#include "PIPE31.h"

namespace DGFEM {

PIPE31::PIPE31(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "PIPE31", nodeIds, dimension, Category::Beam, vtkType, numGauss) {}

} // namespace DGFEM

