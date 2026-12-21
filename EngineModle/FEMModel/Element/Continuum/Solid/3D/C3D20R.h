#pragma once
#include "Solid3DElement.h"

namespace DGFEM {

class C3D20R final : public Solid3DElement {
public:
    C3D20R(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



