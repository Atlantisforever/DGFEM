#include "EquationConstraint.h"

#include <string>

namespace DGFEM {

EquationConstraint::EquationConstraint(int step, std::vector<std::string> data)
    : BindingConstraint("EQUATION", "", step, std::move(data)) {}

std::string EquationConstraint::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

