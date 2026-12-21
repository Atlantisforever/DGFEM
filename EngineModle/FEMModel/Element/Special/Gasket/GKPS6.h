#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GKPS6 final : public GasketElement {
public:
    GKPS6(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
