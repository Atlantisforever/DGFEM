#pragma once

#include "ElectromagneticElement.h"

namespace DGFEM {

class EMC3D8 final : public ElectromagneticElement {
public:
    EMC3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

