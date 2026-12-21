#include "B31.h"

namespace DGFEM {

B31::B31(int id, const std::vector<int>& nodes)
    : BeamElement(id,"B31",nodes,3,2) {}

} // namespace DGFEM


