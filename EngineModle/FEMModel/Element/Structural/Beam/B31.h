#pragma once
#include "BeamElement.h"

namespace DGFEM {

class B31 final : public BeamElement {
public:
    B31(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


