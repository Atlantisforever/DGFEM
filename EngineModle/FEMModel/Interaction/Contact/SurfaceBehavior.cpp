#include "SurfaceBehavior.h"

#include <string>

namespace DGFEM {

SurfaceBehavior::SurfaceBehavior(int step, std::vector<std::string> data)
    : InteractionObject("SURFACE BEHAVIOR", "", step, std::move(data)) {}

const char* SurfaceBehavior::category() const { return "CONTACT"; }
std::string SurfaceBehavior::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

