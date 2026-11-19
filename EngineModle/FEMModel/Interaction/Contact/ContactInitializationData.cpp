#include "ContactInitializationData.h"

#include <string>

namespace DGFEM {

ContactInitializationData::ContactInitializationData(int step, std::vector<std::string> data)
    : InteractionObject("CONTACT INITIALIZATION DATA", "", step, std::move(data)) {}

const char* ContactInitializationData::category() const { return "CONTACT"; }
std::string ContactInitializationData::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

