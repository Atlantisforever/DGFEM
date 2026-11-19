#include "SPRING1.h"

namespace DGFEM {

SPRING1::SPRING1(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"SPRING1",nodes,Category::Structural,3) {}

} // namespace DGFEM



