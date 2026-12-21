#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D6N final : public GasketElement {
public:
    GK3D6N(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
