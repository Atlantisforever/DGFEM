#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class C3D10 final : public GenericElement {
public:
    C3D10(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



