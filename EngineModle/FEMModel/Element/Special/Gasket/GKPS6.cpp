#include "GKPS6.h"
namespace DGFEM {

GKPS6::GKPS6(int id, const std::vector<int>& nodeIds)
    : GasketElement(id, "GKPS6", nodeIds) {}

} // namespace DGFEM

