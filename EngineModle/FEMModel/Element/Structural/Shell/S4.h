#pragma once
#include "ShellElement.h"

namespace DGFEM {

class S4 final : public ShellElement {
public:
    S4(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


