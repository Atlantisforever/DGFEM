#include "ConnectorFriction.h"

#include <string>

namespace DGFEM {

ConnectorFriction::ConnectorFriction(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR FRICTION", "", step, std::move(data)) {}

std::string ConnectorFriction::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

