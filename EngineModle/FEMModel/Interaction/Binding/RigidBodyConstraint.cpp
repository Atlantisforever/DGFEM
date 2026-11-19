#include "RigidBodyConstraint.h"

#include <string>

namespace DGFEM {

RigidBodyConstraint::RigidBodyConstraint(std::string refNode, std::string elset, int step, std::vector<std::string> data)
    : BindingConstraint("RIGID BODY", "", step, std::move(data)), refNode_(std::move(refNode)), elset_(std::move(elset)) {}

std::string RigidBodyConstraint::summary() const { return "ref node=" + refNode_ + ", elset=" + elset_; }

} // namespace DGFEM

