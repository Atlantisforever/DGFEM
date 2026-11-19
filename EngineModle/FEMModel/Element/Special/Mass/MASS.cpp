#include "MASS.h"

namespace DGFEM {

MASS::MASS(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"MASS",nodes,Category::Structural,1) {}

} // namespace DGFEM



