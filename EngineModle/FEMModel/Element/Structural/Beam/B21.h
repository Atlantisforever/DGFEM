#pragma once
#include "BeamElement.h"

namespace DGFEM {

class B21 final : public BeamElement {
public:
    B21(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


