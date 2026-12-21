#include "CPS6.h"

namespace DGFEM {

CPS6::CPS6(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPS6",nodes,2,Category::Solid,22,3) {}

} // namespace DGFEM



