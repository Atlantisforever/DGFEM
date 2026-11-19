#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class CPEG3 final : public GenericElement {
public:
    CPEG3(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

