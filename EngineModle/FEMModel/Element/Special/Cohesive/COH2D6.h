#pragma once
#include "CohesiveElement.h"

namespace DGFEM {

class COH2D6 final : public CohesiveElement {
public:
    COH2D6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


