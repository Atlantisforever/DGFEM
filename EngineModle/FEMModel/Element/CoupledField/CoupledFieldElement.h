#pragma once

#include "../Generic/GenericElement.h"

namespace DGFEM {

class CoupledFieldElement : public GenericElement {
public:
    CoupledFieldElement(int id, std::string type, const std::vector<int>& nodeIds,
                        int dimension, int vtkType, int numGauss)
        : GenericElement(id, std::move(type), nodeIds, dimension,
                         Category::Coupled, vtkType, numGauss) {}
};

} // namespace DGFEM

