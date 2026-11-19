#include "Friction.h"

#include <string>

namespace DGFEM {

Friction::Friction(int step, std::vector<std::string> data)
    : InteractionObject("FRICTION", "", step, std::move(data)) {}

const char* Friction::category() const { return "CONTACT"; }
std::string Friction::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

