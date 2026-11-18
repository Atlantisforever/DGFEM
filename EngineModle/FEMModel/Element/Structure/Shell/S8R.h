#pragma once
#include "../../Generic/GenericElement.h"

namespace DGFEM {

class S8R final : public GenericElement {
public:
    S8R(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM
