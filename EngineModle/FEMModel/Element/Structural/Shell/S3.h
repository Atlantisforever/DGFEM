#pragma once
#include "ShellElement.h"

namespace DGFEM {

class S3 final : public ShellElement {
public:
    S3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


