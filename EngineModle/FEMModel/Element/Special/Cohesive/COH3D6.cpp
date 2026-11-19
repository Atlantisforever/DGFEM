#include "COH3D6.h"

namespace DGFEM {

COH3D6::COH3D6(int id, const std::vector<int>& nodes)
    : CohesiveElement(id,"COH3D6",nodes,3,13,1) {}

} // namespace DGFEM


