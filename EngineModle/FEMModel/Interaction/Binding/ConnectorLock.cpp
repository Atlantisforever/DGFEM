#include "ConnectorLock.h"

#include <string>

namespace DGFEM {

ConnectorLock::ConnectorLock(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR LOCK", "", step, std::move(data)) {}

std::string ConnectorLock::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

