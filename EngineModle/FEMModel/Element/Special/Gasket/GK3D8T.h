#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D8T final : public GasketElement {
public:
    GK3D8T(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
