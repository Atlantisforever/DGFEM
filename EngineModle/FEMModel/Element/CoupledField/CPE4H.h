#pragma once

#include "CoupledFieldElement.h"

namespace DGFEM {

class CPE4H final : public CoupledFieldElement {
public:
    CPE4H(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

