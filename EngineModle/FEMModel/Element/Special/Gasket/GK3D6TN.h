#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D6TN final : public GasketElement {
public:
    GK3D6TN(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
