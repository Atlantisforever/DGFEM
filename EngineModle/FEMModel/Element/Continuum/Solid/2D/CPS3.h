#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPS3 final : public GenericElement {
public:
    CPS3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



