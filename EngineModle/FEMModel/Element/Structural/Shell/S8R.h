#pragma once
#include "ShellElement.h"

namespace DGFEM {

class S8R final : public ShellElement {
public:
    S8R(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


