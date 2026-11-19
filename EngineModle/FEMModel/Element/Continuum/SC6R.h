#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class SC6R final : public GenericElement {
public:
    SC6R(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

