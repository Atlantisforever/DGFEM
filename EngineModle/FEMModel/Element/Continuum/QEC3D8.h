#pragma once
`n#include "../Continuum/GenericElement.h"

namespace DGFEM {
class QEC3D8 final : public GenericElement {
public:
    QEC3D8(int id, const std::vector<int>& nodeIds, int dimension, int vtkType, int numGauss);
};

} // namespace DGFEM

