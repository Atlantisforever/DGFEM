#pragma once

#include "AcousticElement.h"

namespace DGFEM {

class AC1D2 final : public AcousticElement {
public:
    AC1D2(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

