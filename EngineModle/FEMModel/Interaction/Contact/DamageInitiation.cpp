#include "DamageInitiation.h"

#include <string>

namespace DGFEM {

DamageInitiation::DamageInitiation(int step, std::vector<std::string> data)
    : InteractionObject("DAMAGE INITIATION", "", step, std::move(data)) {}

const char* DamageInitiation::category() const { return "CONTACT"; }
std::string DamageInitiation::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

