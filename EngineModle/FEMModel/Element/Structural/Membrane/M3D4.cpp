#include "M3D4.h"

namespace DGFEM {

M3D4::M3D4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "M3D4", nodeIds, dimension, Category::Structural, vtkType, numGauss) {}

} // namespace DGFEM

