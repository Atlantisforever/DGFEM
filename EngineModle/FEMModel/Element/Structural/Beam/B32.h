#pragma once
#include "BeamElement.h"

namespace DGFEM {

class B32 final : public BeamElement {
public:
    B32(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


