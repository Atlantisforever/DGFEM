#pragma once
#include "../../Generic/GenericElement.h"

namespace DGFEM {

class S4 final : public GenericElement {
public:
    S4(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM
