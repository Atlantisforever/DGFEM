#include "C3D10.h"

namespace DGFEM {

C3D10::C3D10(int id, const std::vector<int>& nodes)
    : GenericElement(id,"C3D10",nodes,3,Category::Solid,24,4) {}

} // namespace DGFEM



