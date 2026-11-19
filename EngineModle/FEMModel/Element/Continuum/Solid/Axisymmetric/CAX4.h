#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CAX4 final : public GenericElement {
public:
    CAX4(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



