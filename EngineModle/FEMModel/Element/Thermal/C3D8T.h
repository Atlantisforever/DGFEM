#pragma once

#include "ThermalElement.h"

namespace DGFEM {

class C3D8T final : public ThermalElement {
public:
    C3D8T(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

