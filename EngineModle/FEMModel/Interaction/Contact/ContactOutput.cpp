#include "ContactOutput.h"

#include <string>

namespace DGFEM {

ContactOutput::ContactOutput(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT OUTPUT", "", step, std::move(data)) {}

const char* ContactOutput::category() const { return "CONTACT"; }
std::string ContactOutput::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

