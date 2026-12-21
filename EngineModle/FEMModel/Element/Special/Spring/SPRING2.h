#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class SPRING2 final : public SpecialElement {
public:
    SPRING2(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



