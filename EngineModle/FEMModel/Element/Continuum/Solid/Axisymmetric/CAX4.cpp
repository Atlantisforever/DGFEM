#include "CAX4.h"

namespace DGFEM {

CAX4::CAX4(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CAX4",nodes,2,Category::Solid,9,4) {}

} // namespace DGFEM



