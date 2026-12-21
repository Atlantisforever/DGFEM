#include "C3D4.h"

namespace DGFEM {

C3D4::C3D4(int id, const std::vector<int>& nodes)
    : GenericElement(id,"C3D4",nodes,3,Category::Solid,10,1) {}

} // namespace DGFEM



