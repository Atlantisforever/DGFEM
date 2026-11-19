#include "UniformCoupling.h"

#include <string>

namespace DGFEM {

UniformCoupling::UniformCoupling(int step, std::vector<std::string> data)
    : BindingConstraint("UNIFORM COUPLING", "", step, std::move(data)) {}

std::string UniformCoupling::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

