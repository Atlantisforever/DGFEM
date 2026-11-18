#include "S6.h"

namespace DGFEM {

S6::S6(int id, const std::vector<int>& nodes)
    : GenericElement(id,"S6",nodes,2,Category::Shell,22,3) {}

} // namespace DGFEM
