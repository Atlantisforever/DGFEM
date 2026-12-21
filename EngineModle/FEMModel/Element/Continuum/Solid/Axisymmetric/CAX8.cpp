#include "CAX8.h"

namespace DGFEM {

CAX8::CAX8(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CAX8",nodes,2,Category::Solid,23,4) {}

} // namespace DGFEM



