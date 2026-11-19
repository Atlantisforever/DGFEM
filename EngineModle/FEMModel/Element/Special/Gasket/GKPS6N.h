#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GKPS6N final : public GasketElement {
public:
    GKPS6N(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
