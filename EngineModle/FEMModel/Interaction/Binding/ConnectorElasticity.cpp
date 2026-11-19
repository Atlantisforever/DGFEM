#include "ConnectorElasticity.h"

#include <string>

namespace DGFEM {

ConnectorElasticity::ConnectorElasticity(int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR ELASTICITY", "", step, std::move(data)) {}

std::string ConnectorElasticity::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

