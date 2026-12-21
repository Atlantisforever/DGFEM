#include "C3D20.h"

namespace DGFEM {

C3D20::C3D20(int id, const std::vector<int>& nodes)
    : Solid3DElement(id,"C3D20",nodes,25,8) {}

} // namespace DGFEM



