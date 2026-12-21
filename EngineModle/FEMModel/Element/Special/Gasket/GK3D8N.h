#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D8N final : public GasketElement {
public:
    GK3D8N(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
