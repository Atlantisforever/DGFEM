#include "ContactPair.h"

#include <string>

namespace DGFEM {

ContactPair::ContactPair(std::string interaction, int step, std::vector<std::string> data)
    : InteractionObject("CONTACT PAIR", "", step, std::move(data)), interaction_(std::move(interaction)) {}

const char* ContactPair::category() const { return "CONTACT"; }
std::string ContactPair::summary() const { return "interaction=" + interaction_ + ", data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

