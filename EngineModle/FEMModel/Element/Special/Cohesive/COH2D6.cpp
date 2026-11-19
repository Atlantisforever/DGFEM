#include "COH2D6.h"

namespace DGFEM {

COH2D6::COH2D6(int id, const std::vector<int>& nodes)
    : CohesiveElement(id,"COH2D6",nodes,2,22,1) {}

} // namespace DGFEM


