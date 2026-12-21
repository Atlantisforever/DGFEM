#include "ClearanceDefinition.h"

#include <string>

namespace DGFEM {

ClearanceDefinition::ClearanceDefinition(int step, std::vector<std::string> data)
    : InteractionObject("CLEARANCE DEFINITION", "", step, std::move(data)) {}

const char* ClearanceDefinition::category() const { return "CONTACT"; }
std::string ClearanceDefinition::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

