#pragma once

#include "ElectromagneticElement.h"

namespace DGFEM {

class EC3D8R final : public ElectromagneticElement {
public:
    EC3D8R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

