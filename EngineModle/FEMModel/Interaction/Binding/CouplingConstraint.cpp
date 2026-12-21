#include "CouplingConstraint.h"

#include <string>

namespace DGFEM {

CouplingConstraint::CouplingConstraint(std::string name, int step, std::vector<std::string> data)
    : BindingConstraint("COUPLING", std::move(name), step, std::move(data)) {}

std::string CouplingConstraint::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

