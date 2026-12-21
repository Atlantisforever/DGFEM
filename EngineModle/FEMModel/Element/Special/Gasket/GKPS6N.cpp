#include "GKPS6N.h"
namespace DGFEM {

GKPS6N::GKPS6N(int id, const std::vector<int>& nodeIds)
    : GasketElement(id, "GKPS6N", nodeIds) {}

} // namespace DGFEM

