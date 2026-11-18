#include "S8.h"

namespace DGFEM {

S8::S8(int id, const std::vector<int>& nodes)
    : GenericElement(id,"S8",nodes,2,Category::Shell,23,4) {}

} // namespace DGFEM
