#pragma once
#include "ShellElement.h"

namespace DGFEM {

class S6 final : public ShellElement {
public:
    S6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


