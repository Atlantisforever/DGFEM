#pragma once

#include "CoupledFieldElement.h"

namespace DGFEM {

class C3D4E final : public CoupledFieldElement {
public:
    C3D4E(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

