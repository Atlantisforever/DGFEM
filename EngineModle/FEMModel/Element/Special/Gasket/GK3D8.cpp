#include "GK3D8.h"
namespace DGFEM {

GK3D8::GK3D8(int id, const std::vector<int>& nodeIds)
    : GasketElement(id, "GK3D8", nodeIds, 12) {}

} // namespace DGFEM

