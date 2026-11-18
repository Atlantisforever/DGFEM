#pragma once
#include "../../Generic/GenericElement.h"

namespace DGFEM {

class S8 final : public GenericElement {
public:
    S8(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM
