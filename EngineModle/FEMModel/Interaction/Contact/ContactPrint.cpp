#include "ContactPrint.h"

#include <string>

namespace DGFEM {

ContactPrint::ContactPrint(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT PRINT", "", step, std::move(data)) {}

const char* ContactPrint::category() const { return "CONTACT"; }
std::string ContactPrint::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

