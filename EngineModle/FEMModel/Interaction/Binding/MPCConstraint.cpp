#include "MPCConstraint.h"

#include <string>

namespace DGFEM {

MPCConstraint::MPCConstraint(int step, std::vector<std::string> data)
    : BindingConstraint("MPC", "", step, std::move(data)) {}

std::string MPCConstraint::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

