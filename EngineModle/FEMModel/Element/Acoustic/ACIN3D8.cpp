#include "ACIN3D8.h"
namespace DGFEM {

ACIN3D8::ACIN3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : AcousticElement(id, "ACIN3D8", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


