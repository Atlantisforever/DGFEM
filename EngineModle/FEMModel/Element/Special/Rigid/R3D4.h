#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class R3D4 final : public SpecialElement {
public:
    R3D4(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



