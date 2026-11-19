#pragma once

#include "ThermalElement.h"

namespace DGFEM {

class DC2D4 final : public ThermalElement {
public:
    DC2D4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

