#include "ContactExclusion.h"

#include <string>

namespace DGFEM {

ContactExclusion::ContactExclusion(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT EXCLUSIONS", "", step, std::move(data)) {}

const char* ContactExclusion::category() const { return "CONTACT"; }
std::string ContactExclusion::summary() const { return "exclusions, data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

