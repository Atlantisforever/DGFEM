#include "CPE3.h"

namespace DGFEM {

CPE3::CPE3(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPE3",nodes,2,Category::Solid,5,1) {}

} // namespace DGFEM



