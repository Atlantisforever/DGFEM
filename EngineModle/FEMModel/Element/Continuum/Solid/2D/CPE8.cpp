#include "CPE8.h"

namespace DGFEM {

CPE8::CPE8(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CPE8",nodes,2,Category::Solid,23,4) {}

} // namespace DGFEM



