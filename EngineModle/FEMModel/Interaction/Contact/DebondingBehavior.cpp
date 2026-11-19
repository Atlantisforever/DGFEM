#include "DebondingBehavior.h"

#include <string>

namespace DGFEM {

DebondingBehavior::DebondingBehavior(int step, std::vector<std::string> data)
    : InteractionObject("DEBONDING BEHAVIOR", "", step, std::move(data)) {}

const char* DebondingBehavior::category() const { return "CONTACT"; }
std::string DebondingBehavior::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

