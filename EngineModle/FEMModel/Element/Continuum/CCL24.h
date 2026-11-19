#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class CCL24 final : public GenericElement {
public:
    CCL24(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

