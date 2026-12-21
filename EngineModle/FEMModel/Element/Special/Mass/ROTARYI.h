#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class ROTARYI final : public SpecialElement {
public:
    ROTARYI(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



