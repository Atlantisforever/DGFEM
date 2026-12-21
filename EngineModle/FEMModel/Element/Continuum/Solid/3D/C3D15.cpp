#include "C3D15.h"

namespace DGFEM {

C3D15::C3D15(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : GenericElement(id, "C3D15", nodeIds, dimension, Category::Solid, vtkType, numGauss) {}

} // namespace DGFEM

