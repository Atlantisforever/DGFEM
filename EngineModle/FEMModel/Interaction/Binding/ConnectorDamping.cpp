#include "ConnectorDamping.h"

#include <string>

namespace DGFEM {

ConnectorDamping::ConnectorDamping(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR DAMPING", "", step, std::move(data)) {}

std::string ConnectorDamping::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

