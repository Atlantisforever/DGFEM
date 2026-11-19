#include "CONN3D2.h"

namespace DGFEM {

CONN3D2::CONN3D2(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"CONN3D2",nodes,Category::Structural,3) {}

} // namespace DGFEM



