#pragma once

#include "CoupledFieldElement.h"

namespace DGFEM {

class C3D10H final : public CoupledFieldElement {
public:
    C3D10H(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

