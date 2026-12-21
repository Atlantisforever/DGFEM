#include "KinematicCoupling.h"

#include <string>

namespace DGFEM {

KinematicCoupling::KinematicCoupling(int step, std::vector<std::string> data)
    : BindingConstraint("KINEMATIC COUPLING", "", step, std::move(data)) {}

std::string KinematicCoupling::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

