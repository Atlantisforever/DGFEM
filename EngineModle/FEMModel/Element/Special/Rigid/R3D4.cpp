#include "R3D4.h"

namespace DGFEM {

R3D4::R3D4(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"R3D4",nodes,Category::Structural,9) {}

} // namespace DGFEM



