#include "COH2D4.h"

namespace DGFEM {

COH2D4::COH2D4(int id, const std::vector<int>& nodes)
    : CohesiveElement(id,"COH2D4",nodes,2,9,1) {}

} // namespace DGFEM


