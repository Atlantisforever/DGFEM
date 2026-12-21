#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class R3D3 final : public SpecialElement {
public:
    R3D3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



