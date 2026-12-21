#pragma once
#include "ShellElement.h"

namespace DGFEM {

class S8 final : public ShellElement {
public:
    S8(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


