#pragma once

#include "ThermalElement.h"

namespace DGFEM {

class CAX4RT final : public ThermalElement {
public:
    CAX4RT(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

