#pragma once
#include "../../Generic/GenericElement.h"

namespace DGFEM {

class S6 final : public GenericElement {
public:
    S6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM
