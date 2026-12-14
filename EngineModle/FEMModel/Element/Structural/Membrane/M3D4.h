#pragma once

#include "../../Generic/GenericElement.h"

namespace DGFEM {
class M3D4 final : public GenericElement {
public:
    M3D4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

