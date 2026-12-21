#pragma once

#include "AcousticElement.h"

namespace DGFEM {

class ACIN3D8 final : public AcousticElement {
public:
    ACIN3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

