#pragma once

#include "../Generic/GenericElement.h"

namespace DGFEM {

class ElectromagneticElement : public GenericElement {
public:
    ElectromagneticElement(int id, std::string type, const std::vector<int>& nodeIds,
                           int dimension, int vtkType, int numGauss)
        : GenericElement(id, std::move(type), nodeIds, dimension,
                         Category::Electromagnetic, vtkType, numGauss) {}
};

} // namespace DGFEM

