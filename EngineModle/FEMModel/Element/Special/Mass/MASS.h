#pragma once
#include "../SpecialElement.h"

namespace DGFEM {

class MASS final : public SpecialElement {
public:
    MASS(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



