#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPS6 final : public GenericElement {
public:
    CPS6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



