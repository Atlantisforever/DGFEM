#include "TieConstraint.h"

#include <string>

namespace DGFEM {

TieConstraint::TieConstraint(std::string name, int step, std::vector<std::string> data)
    : BindingConstraint("TIE", std::move(name), step, std::move(data)) {}

std::string TieConstraint::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

