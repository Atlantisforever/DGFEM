#include "S4.h"

namespace DGFEM {

S4::S4(int id, const std::vector<int>& nodes)
    : GenericElement(id,"S4",nodes,2,Category::Shell,9,4) {}

} // namespace DGFEM
