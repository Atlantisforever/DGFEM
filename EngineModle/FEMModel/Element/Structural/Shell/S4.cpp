#include "S4.h"

namespace DGFEM {

S4::S4(int id, const std::vector<int>& nodes)
    : ShellElement(id, "S4", nodes, 9, 4) {}

} // namespace DGFEM


