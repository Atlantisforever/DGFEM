#include "CPS3.h"

namespace DGFEM {

CPS3::CPS3(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPS3",nodes,2,Category::Solid,5,1) {}

} // namespace DGFEM



