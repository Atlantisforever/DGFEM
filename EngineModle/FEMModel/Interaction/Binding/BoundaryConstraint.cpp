#include "BoundaryConstraint.h"

#include <string>

namespace DGFEM {

BoundaryConstraint::BoundaryConstraint(int step, std::vector<std::string> data)
    : BindingConstraint("BOUNDARY CONSTRAINT", "", step, std::move(data)) {}

std::string BoundaryConstraint::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

