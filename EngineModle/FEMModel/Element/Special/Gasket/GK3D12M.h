#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D12M final : public GasketElement {
public:
    GK3D12M(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
