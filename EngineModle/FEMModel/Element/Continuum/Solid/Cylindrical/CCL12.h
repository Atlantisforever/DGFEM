#pragma once

#include "../../../Generic/GenericElement.h"

namespace DGFEM {
class CCL12 final : public GenericElement {
public:
    CCL12(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

