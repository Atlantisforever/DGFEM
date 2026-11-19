#include "ConnectorBehavior.h"

#include <string>

namespace DGFEM {

ConnectorBehavior::ConnectorBehavior(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR BEHAVIOR", "", step, std::move(data)) {}

std::string ConnectorBehavior::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

