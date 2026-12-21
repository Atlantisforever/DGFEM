#include "Q3D8.h"

namespace DGFEM {

Q3D8::Q3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "Q3D8", nodeIds, dimension, Category::Coupled, vtkType, numGauss) {}

} // namespace DGFEM

