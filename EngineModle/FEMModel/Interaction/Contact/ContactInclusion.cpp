#include "ContactInclusion.h"

#include <string>

namespace DGFEM {

ContactInclusion::ContactInclusion(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT INCLUSIONS", "", step, std::move(data)) {}

const char* ContactInclusion::category() const { return "CONTACT"; }
std::string ContactInclusion::summary() const { return "inclusions, data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

