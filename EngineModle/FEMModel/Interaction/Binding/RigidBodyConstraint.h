#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class RigidBodyConstraint final : public BindingConstraint {
public:
    RigidBodyConstraint(std::string refNode, std::string elset, int step, std::vector<std::string> data);
    
    std::string summary() const override;
    std::unique_ptr<RigidBody> makeRigid(FemModle& model) const override;
private:
    std::string refNode_;
    std::string elset_;
};

} // namespace DGFEM
