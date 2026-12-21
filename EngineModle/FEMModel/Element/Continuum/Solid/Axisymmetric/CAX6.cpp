#include "CAX6.h"

namespace DGFEM {

CAX6::CAX6(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CAX6",nodes,2,Category::Solid,22,3) {}

} // namespace DGFEM



