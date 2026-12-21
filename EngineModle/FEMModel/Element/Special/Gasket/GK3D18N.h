#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GK3D18N final : public GasketElement {
public:
    GK3D18N(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
