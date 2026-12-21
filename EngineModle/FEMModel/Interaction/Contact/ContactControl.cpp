#include "ContactControl.h"

#include <string>

namespace DGFEM {

ContactControl::ContactControl(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT CONTROL", "", step, std::move(data)) {}

const char* ContactControl::category() const { return "CONTACT"; }
std::string ContactControl::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

