#include "DamageEvolution.h"

#include <string>

namespace DGFEM {

DamageEvolution::DamageEvolution(int step, std::vector<std::string> data)
    : InteractionObject("DAMAGE EVOLUTION", "", step, std::move(data)) {}

const char* DamageEvolution::category() const { return "CONTACT"; }
std::string DamageEvolution::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

