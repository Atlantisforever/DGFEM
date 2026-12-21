#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GKPS4 final : public GasketElement {
public:
    GKPS4(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
