#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GKPE6 final : public GasketElement {
public:
    GKPE6(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
