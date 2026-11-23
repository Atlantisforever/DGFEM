#include "ROTARYI.h"

namespace DGFEM {

ROTARYI::ROTARYI(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"ROTARYI",nodes,Category::RotaryInertia,1) {}

} // namespace DGFEM



