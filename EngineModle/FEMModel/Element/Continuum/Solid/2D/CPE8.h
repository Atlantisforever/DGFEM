#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPE8 final : public GenericElement {
public:
    CPE8(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



