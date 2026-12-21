#include "GeneralContact.h"

#include <string>

namespace DGFEM {

GeneralContact::GeneralContact(std::string op, int step, std::vector<std::string> data)
    : InteractionObject("CONTACT", "", step, std::move(data)), op_(std::move(op)) {}

const char* GeneralContact::category() const { return "CONTACT"; }
std::string GeneralContact::summary() const { return "op=" + op_ + ", data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

