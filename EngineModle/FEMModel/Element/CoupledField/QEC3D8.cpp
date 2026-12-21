#include "QEC3D8.h"

namespace DGFEM {

QEC3D8::QEC3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "QEC3D8", nodeIds, dimension, Category::Coupled, vtkType, numGauss) {}

} // namespace DGFEM

