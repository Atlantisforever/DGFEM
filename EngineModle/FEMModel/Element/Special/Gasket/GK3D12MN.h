#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D12MN final : public GasketElement {
public:
    GK3D12MN(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
