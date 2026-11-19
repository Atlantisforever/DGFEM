#pragma once
#include "CohesiveElement.h"

namespace DGFEM {

class COH3D6 final : public CohesiveElement {
public:
    COH3D6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


