#include "DistributingCoupling.h"

#include <string>

namespace DGFEM {

DistributingCoupling::DistributingCoupling(int step, std::vector<std::string> data)
    : BindingConstraint("DISTRIBUTING COUPLING", "", step, std::move(data)) {}

std::string DistributingCoupling::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

