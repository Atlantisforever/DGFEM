#include "C3D8.h"

namespace DGFEM {

C3D8::C3D8(int id, const std::vector<int>& nodes)
    : Solid3DElement(id,"C3D8",nodes,12,8) {}

} // namespace DGFEM



