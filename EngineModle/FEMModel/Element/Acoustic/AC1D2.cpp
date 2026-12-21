#include "AC1D2.h"
namespace DGFEM {

AC1D2::AC1D2(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss)
    : AcousticElement(id, "AC1D2", nodeIds, dimension, vtkType, numGauss) {}

} // namespace DGFEM


