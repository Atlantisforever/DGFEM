#include "ContactPropertyAssignment.h"

#include <string>

namespace DGFEM {

ContactPropertyAssignment::ContactPropertyAssignment(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT PROPERTY ASSIGNMENT", "", step, std::move(data)) {}

const char* ContactPropertyAssignment::category() const { return "CONTACT"; }
std::string ContactPropertyAssignment::summary() const { return "property assignments, data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

