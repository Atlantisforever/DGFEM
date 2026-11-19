#include "C3D8R.h"

namespace DGFEM {

C3D8R::C3D8R(int id, const std::vector<int>& nodes)
    : Solid3DElement(id,"C3D8R",nodes,12,1,true) {}

} // namespace DGFEM



