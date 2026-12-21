#include "ConnectorActuation.h"

#include <string>

namespace DGFEM {

ConnectorActuation::ConnectorActuation(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR ACTUATION", "", step, std::move(data)) {}

std::string ConnectorActuation::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

