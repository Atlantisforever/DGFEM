#pragma once

#include "../../Generic/GenericElement.h"

namespace DGFEM {
class COHAX4P final : public GenericElement {
public:
    COHAX4P(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

