#pragma once

#include "CoupledFieldElement.h"

namespace DGFEM {

class C3D8P final : public CoupledFieldElement {
public:
    C3D8P(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

