#include "T2D2.h"

namespace DGFEM {

T2D2::T2D2(int id, const std::vector<int>& nodes)
    : RodElement(id,"T2D2",nodes,2,2,1) {}

} // namespace DGFEM


