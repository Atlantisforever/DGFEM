#include "B21.h"

namespace DGFEM {

B21::B21(int id, const std::vector<int>& nodes)
    : BeamElement(id,"B21",nodes,3,2) {}

} // namespace DGFEM


