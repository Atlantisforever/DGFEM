#pragma once

#include "ThermalElement.h"

namespace DGFEM {

class DC1D2 final : public ThermalElement {
public:
    DC1D2(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

