#include "ContactDamping.h"

#include <string>

namespace DGFEM {

ContactDamping::ContactDamping(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT DAMPING", "", step, std::move(data)) {}

const char* ContactDamping::category() const { return "CONTACT"; }
std::string ContactDamping::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

