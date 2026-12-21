#pragma once
#include "BeamElement.h"

namespace DGFEM {

class B33 final : public BeamElement {
public:
    B33(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


