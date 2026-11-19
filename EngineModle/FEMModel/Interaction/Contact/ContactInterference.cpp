#include "ContactInterference.h"

#include <string>

namespace DGFEM {

ContactInterference::ContactInterference(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT INTERFERENCE", "", step, std::move(data)) {}

const char* ContactInterference::category() const { return "CONTACT"; }
std::string ContactInterference::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

