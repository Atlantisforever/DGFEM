#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPE6 final : public GenericElement {
public:
    CPE6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



