#include "CPE6.h"

namespace DGFEM {

CPE6::CPE6(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPE6",nodes,2,Category::Solid,22,3) {}

} // namespace DGFEM



