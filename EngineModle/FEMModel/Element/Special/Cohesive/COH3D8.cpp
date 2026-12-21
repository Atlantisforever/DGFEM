#include "COH3D8.h"

namespace DGFEM {

COH3D8::COH3D8(int id, const std::vector<int>& nodeIds)
    : CohesiveElement(id, "COH3D8", nodeIds, 3, 12, 1) {}

} // namespace DGFEM


