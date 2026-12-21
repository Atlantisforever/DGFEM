#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D8TN final : public GasketElement {
public:
    GK3D8TN(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
