#include "T3D2.h"

namespace DGFEM {

T3D2::T3D2(int id, const std::vector<int>& nodes)
    : RodElement(id,"T3D2",nodes,3,3,1) {}

} // namespace DGFEM


