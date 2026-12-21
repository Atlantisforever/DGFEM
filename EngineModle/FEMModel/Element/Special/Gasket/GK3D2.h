#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D2 final : public GasketElement {
public:
    GK3D2(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
