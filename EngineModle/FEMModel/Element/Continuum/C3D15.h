#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class C3D15 final : public GenericElement {
public:
    C3D15(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

