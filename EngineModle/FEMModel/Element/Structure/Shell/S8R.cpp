#include "S8R.h"

namespace DGFEM {

S8R::S8R(int id, const std::vector<int>& nodes)
    : GenericElement(id,"S8R",nodes,2,Category::Shell,23,1) {}

} // namespace DGFEM
