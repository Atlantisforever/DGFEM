#include "CohesiveBehavior.h"

#include <string>

namespace DGFEM {

CohesiveBehavior::CohesiveBehavior(int step, std::vector<std::string> data)
    : InteractionObject("COHESIVE BEHAVIOR", "", step, std::move(data)) {}

const char* CohesiveBehavior::category() const { return "CONTACT"; }
std::string CohesiveBehavior::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

