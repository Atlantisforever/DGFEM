#pragma once
#include "RodElement.h"

namespace DGFEM {

class T2D3 final : public RodElement {
public:
    T2D3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


