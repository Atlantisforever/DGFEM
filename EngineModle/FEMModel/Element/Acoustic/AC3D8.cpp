#include "AC3D8.h"
namespace DGFEM {

AC3D8::AC3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : AcousticElement(id, "AC3D8", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


