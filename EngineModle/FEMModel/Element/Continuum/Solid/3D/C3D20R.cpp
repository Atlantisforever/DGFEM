#include "C3D20R.h"

namespace DGFEM {

C3D20R::C3D20R(int id, const std::vector<int>& nodes)
    : Solid3DElement(id,"C3D20R",nodes,25,8,true) {}

} // namespace DGFEM



