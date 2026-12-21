#pragma once

#include "../SpecialElement.h"

namespace DGFEM {

class GasketBehavior;

class GasketElement : public SpecialElement {
public:
    GasketElement(int id, std::string type, const std::vector<int>& nodeIds,
                  int vtkType = 12)
        : SpecialElement(id, std::move(type), nodeIds,
                         Category::Gasket, vtkType) {}

    GasketBehavior* behavior() const { return behavior_; }
    void setBehavior(GasketBehavior* behavior) { behavior_ = behavior; }

private:
    GasketBehavior* behavior_ = nullptr;
};

} // namespace DGFEM
