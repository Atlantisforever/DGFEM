#pragma once

#include "../../Generic/GenericElement.h"

namespace DGFEM {
class PIPE31 final : public GenericElement {
public:
    PIPE31(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

