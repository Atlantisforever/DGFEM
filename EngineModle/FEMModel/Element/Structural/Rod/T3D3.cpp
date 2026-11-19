#include "T3D3.h"

namespace DGFEM {

T3D3::T3D3(int id, const std::vector<int>& nodes)
    : RodElement(id,"T3D3",nodes,3,21,2) {}

} // namespace DGFEM


