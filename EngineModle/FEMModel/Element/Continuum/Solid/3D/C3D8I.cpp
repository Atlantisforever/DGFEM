#include "C3D8I.h"

namespace DGFEM {

C3D8I::C3D8I(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "C3D8I", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

