#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPE4 final : public GenericElement {
public:
    CPE4(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



