#pragma once

#include "GasketElement.h"

namespace DGFEM {

class GKPE4 final : public GasketElement {
public:
    GKPE4(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM
