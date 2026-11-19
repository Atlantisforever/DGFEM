#pragma once

#include "../Generic/GenericElement.h"

namespace DGFEM {

class ThermalElement : public GenericElement {
public:
    ThermalElement(int id, std::string type, const std::vector<int>& nodeIds,
                   int dimension, int vtkType, int numGauss)
        : GenericElement(id, std::move(type), nodeIds, dimension,
                         Category::Thermal, vtkType, numGauss) {}
};

} // namespace DGFEM

