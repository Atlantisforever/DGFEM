#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GKPS4N final : public GasketElement {
public:
    GKPS4N(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
