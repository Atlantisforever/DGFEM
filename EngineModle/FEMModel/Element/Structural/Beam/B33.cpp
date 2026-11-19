#include "B33.h"

namespace DGFEM {

B33::B33(int id, const std::vector<int>& nodes)
    : BeamElement(id,"B33",nodes,21,3) {}

} // namespace DGFEM


