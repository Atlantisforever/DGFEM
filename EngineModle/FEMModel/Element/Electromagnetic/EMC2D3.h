#pragma once

#include "ElectromagneticElement.h"

namespace DGFEM {

class EMC2D3 final : public ElectromagneticElement {
public:
    EMC2D3(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

