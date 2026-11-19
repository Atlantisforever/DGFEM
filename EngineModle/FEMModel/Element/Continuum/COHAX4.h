#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class COHAX4 final : public GenericElement {
public:
    COHAX4(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

