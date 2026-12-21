#include "CAX3.h"

namespace DGFEM {

CAX3::CAX3(int id, const std::vector<int>& nodes)
    : GenericElement(id,"CAX3",nodes,2,Category::Solid,5,1) {}

} // namespace DGFEM



