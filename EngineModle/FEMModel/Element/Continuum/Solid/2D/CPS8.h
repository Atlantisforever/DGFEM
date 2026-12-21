#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPS8 final : public GenericElement {
public:
    CPS8(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



