#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CPE3 final : public GenericElement {
public:
    CPE3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



