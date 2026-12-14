#pragma once

#include "../../../Generic/GenericElement.h"

namespace DGFEM {
class CPEG4 final : public GenericElement {
public:
    CPEG4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

