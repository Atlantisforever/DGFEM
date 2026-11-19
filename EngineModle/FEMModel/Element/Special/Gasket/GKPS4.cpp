#include "GKPS4.h"
namespace DGFEM {

GKPS4::GKPS4(int id, const std::vector<int>& nodeIds)
    : GasketElement(id, "GKPS4", nodeIds) {}

} // namespace DGFEM

