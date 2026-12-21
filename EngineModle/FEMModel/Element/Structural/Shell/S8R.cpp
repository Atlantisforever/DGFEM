#include "S8R.h"

namespace DGFEM {

S8R::S8R(int id, const std::vector<int>& nodes)
    : ShellElement(id, "S8R", nodes, 23, 1, true) {}

} // namespace DGFEM


