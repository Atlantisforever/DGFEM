#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D6 final : public GasketElement {
public:
    GK3D6(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
