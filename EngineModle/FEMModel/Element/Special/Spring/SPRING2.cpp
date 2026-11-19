#include "SPRING2.h"

namespace DGFEM {

SPRING2::SPRING2(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"SPRING2",nodes,Category::Structural,3) {}

} // namespace DGFEM



