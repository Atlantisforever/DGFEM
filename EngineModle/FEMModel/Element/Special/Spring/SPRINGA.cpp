#include "SPRINGA.h"

namespace DGFEM {

SPRINGA::SPRINGA(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"SPRINGA",nodes,Category::Spring,3) {}

} // namespace DGFEM



