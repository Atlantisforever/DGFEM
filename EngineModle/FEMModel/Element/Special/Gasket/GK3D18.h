#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D18 final : public GasketElement {
public:
    GK3D18(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
