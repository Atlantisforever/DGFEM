#pragma once

#include "../../../Core/Section.h"

namespace DGFEM {

class GasketBehavior;

class GasketSection final : public Section {
public:
    GasketSection(std::string elset, std::string behavior)
        : Section("GASKET SECTION"), elset_(std::move(elset)), behavior_(std::move(behavior)) {}

    std::string kind() const override { return "GASKET"; }
    const std::string& elsetName() const override { return elset_; }
    const std::string& materialName() const override { return behavior_; }
    const std::string& behaviorName() const { return behavior_; }
    GasketBehavior* behavior() const { return behaviorPtr_; }
    void setBehavior(GasketBehavior* behavior) { behaviorPtr_ = behavior; }

private:
    std::string elset_;
    std::string behavior_;
    GasketBehavior* behaviorPtr_ = nullptr;
};

} // namespace DGFEM
