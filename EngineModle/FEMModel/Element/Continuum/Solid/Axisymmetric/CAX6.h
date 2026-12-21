#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CAX6 final : public GenericElement {
public:
    CAX6(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



