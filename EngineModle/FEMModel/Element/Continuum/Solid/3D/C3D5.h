#pragma once
#include "Solid3DElement.h"

namespace DGFEM {

class C3D5 final : public Solid3DElement {
public:
    C3D5(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



