#include "B22.h"

namespace DGFEM {

B22::B22(int id, const std::vector<int>& nodes)
    : BeamElement(id,"B22",nodes,21,2) {}

} // namespace DGFEM


