#pragma once
#include "Solid3DElement.h"

namespace DGFEM {

class C3D8R final : public Solid3DElement {
public:
    C3D8R(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



