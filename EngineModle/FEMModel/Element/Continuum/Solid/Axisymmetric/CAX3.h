#pragma once
#include "../../../Generic/GenericElement.h"

namespace DGFEM {

class CAX3 final : public GenericElement {
public:
    CAX3(int id, const std::vector<int>& nodes);
};

} // namespace DGFEM



