#include "ConnectorDamage.h"

#include <string>

namespace DGFEM {

ConnectorDamage::ConnectorDamage(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR DAMAGE", "", step, std::move(data)) {}

std::string ConnectorDamage::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

