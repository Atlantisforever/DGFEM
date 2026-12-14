#include "M3D8.h"

namespace DGFEM {

M3D8::M3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "M3D8", nodeIds, dimension, Category::Structural, vtkType, numGauss) {}

} // namespace DGFEM

