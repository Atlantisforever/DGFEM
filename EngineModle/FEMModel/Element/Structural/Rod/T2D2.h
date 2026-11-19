#pragma once
#include "RodElement.h"

namespace DGFEM {

class T2D2 final : public RodElement {
public:
    T2D2(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


