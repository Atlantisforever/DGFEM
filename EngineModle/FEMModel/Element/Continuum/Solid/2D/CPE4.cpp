#include "CPE4.h"

namespace DGFEM {

CPE4::CPE4(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPE4",nodes,2,Category::Solid,9,4) {}

} // namespace DGFEM



