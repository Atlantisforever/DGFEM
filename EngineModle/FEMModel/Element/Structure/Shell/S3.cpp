#include "S3.h"

namespace DGFEM {

S3::S3(int id, const std::vector<int>& nodes)
    : GenericElement(id,"S3",nodes,2,Category::Shell,5,1) {}

} // namespace DGFEM
