#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class Q3D8 final : public GenericElement {
public:
    Q3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

