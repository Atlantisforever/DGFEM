#pragma once
#include "CohesiveElement.h"

namespace DGFEM {

class COH2D4 final : public CohesiveElement {
public:
    COH2D4(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


