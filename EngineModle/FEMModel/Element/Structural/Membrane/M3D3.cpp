#include "M3D3.h"

namespace DGFEM {

M3D3::M3D3(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "M3D3", nodeIds, dimension, Category::Structural, vtkType, numGauss) {}

} // namespace DGFEM

