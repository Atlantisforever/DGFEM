#include "S3.h"

namespace DGFEM {

S3::S3(int id, const std::vector<int>& nodes)
    : ShellElement(id, "S3", nodes, 5, 1) {}

} // namespace DGFEM


