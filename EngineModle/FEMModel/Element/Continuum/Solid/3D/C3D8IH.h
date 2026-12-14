#pragma once

#include "../../../Generic/GenericElement.h"

namespace DGFEM {
class C3D8IH final : public GenericElement {
public:
    C3D8IH(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

