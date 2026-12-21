#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class CONN3D2 final : public SpecialElement {
public:
    CONN3D2(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



