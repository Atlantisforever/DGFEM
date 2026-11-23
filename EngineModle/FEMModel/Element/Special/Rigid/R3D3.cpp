#include "R3D3.h"

namespace DGFEM {

R3D3::R3D3(int id, const std::vector<int>& nodes)
    : SpecialElement(id,"R3D3",nodes,Category::Rigid,5) {}

} // namespace DGFEM



