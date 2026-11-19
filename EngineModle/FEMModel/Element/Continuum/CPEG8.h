#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class CPEG8 final : public GenericElement {
public:
    CPEG8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

