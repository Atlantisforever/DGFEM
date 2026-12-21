#pragma once

#include "../../Generic/GenericElement.h"

namespace DGFEM {
class M3D9R final : public GenericElement {
public:
    M3D9R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

