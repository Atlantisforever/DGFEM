#pragma once

#include "../Generic/GenericElement.h"

namespace DGFEM {

class AcousticElement : public GenericElement {
public:
    AcousticElement(int id, std::string type, const std::vector<int>& nodeIds,
                    int dimension, int vtkType, int numGauss)
        : GenericElement(id, std::move(type), nodeIds, dimension,
                         Category::Acoustic, vtkType, numGauss) {}
};

} // namespace DGFEM

