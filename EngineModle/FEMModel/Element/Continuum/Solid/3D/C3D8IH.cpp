#include "C3D8IH.h"

namespace DGFEM {

C3D8IH::C3D8IH(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "C3D8IH", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

