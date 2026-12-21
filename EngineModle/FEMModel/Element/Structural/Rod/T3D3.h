#pragma once
#include "RodElement.h"

namespace DGFEM {

class T3D3 final : public RodElement {
public:
    T3D3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM


