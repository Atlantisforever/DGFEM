#include "ConnectorStop.h"

#include <string>

namespace DGFEM {

ConnectorStop::ConnectorStop(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR STOP", "", step, std::move(data)) {}

std::string ConnectorStop::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

