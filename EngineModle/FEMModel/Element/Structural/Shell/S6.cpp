#include "S6.h"

namespace DGFEM {

S6::S6(int id, const std::vector<int>& nodes)
    : ShellElement(id, "S6", nodes, 22, 3) {}

} // namespace DGFEM


