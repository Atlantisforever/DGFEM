#pragma once

#include "../../Generic/GenericElement.h"

namespace DGFEM {
class SC8R final : public GenericElement {
public:
    SC8R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

