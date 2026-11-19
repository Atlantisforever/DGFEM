#include "CPS8.h"

namespace DGFEM {

CPS8::CPS8(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPS8",nodes,2,Category::Solid,23,4) {}

} // namespace DGFEM



