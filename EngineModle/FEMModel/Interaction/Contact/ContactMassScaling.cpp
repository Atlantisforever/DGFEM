#include "ContactMassScaling.h"

#include <string>

namespace DGFEM {

ContactMassScaling::ContactMassScaling(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT MASS SCALING", "", step, std::move(data)) {}

const char* ContactMassScaling::category() const { return "CONTACT"; }
std::string ContactMassScaling::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

