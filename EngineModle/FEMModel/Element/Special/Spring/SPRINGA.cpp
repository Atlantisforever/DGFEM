#include "SPRINGA.h"

namespace DGFEM {

SPRINGA::SPRINGA(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"SPRINGA",nodes,Category::Structural,3) {}

} // namespace DGFEM



