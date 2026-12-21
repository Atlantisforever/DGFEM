#pragma once

#include "../../Generic/GenericElement.h"

namespace DGFEM {
class M3D8 final : public GenericElement {
public:
    M3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

