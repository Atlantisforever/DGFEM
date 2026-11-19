#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D6T final : public GasketElement {
public:
    GK3D6T(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
