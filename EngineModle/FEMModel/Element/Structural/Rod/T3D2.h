#pragma once
#include "RodElement.h"

namespace DGFEM {

class T3D2 final : public RodElement {
public:
    T3D2(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


