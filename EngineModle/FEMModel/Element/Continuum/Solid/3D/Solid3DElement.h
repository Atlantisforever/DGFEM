#pragma once
#include "../../../Generic/GenericElement.h"
namespace DGFEM {
class Solid3DElement : public GenericElement {
protected:
    Solid3DElement(int id, std::string type, const std::vector<int>& nodes,
                   int vtkType, int gauss, bool reduced = false)
        : GenericElement(id, std::move(type), nodes, 3, Category::Solid,
                         vtkType, gauss, reduced) { setHourglassControl(reduced); }
};
}



