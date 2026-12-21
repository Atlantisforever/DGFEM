#include "B32.h"

namespace DGFEM {

B32::B32(int id, const std::vector<int>& nodes)
    : BeamElement(id,"B32",nodes,21,2) {}

} // namespace DGFEM


