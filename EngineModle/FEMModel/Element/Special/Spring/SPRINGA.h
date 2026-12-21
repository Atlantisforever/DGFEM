#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class SPRINGA final : public SpecialElement {
public:
    SPRINGA(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



