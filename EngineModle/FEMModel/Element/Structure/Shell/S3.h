#pragma once
#include "../../Generic/GenericElement.h"

namespace DGFEM {

class S3 final : public GenericElement {
public:
    S3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM
