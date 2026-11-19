#pragma once
#include "BeamElement.h"

namespace DGFEM {

class B22 final : public BeamElement {
public:
    B22(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


