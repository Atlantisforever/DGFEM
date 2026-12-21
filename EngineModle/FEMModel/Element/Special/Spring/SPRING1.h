#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class SPRING1 final : public SpecialElement {
public:
    SPRING1(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



