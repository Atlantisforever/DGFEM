#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CAX8 final : public GenericElement {
public:
    CAX8(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



