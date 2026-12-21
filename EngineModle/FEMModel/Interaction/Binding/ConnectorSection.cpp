#include "ConnectorSection.h"

#include <string>

namespace DGFEM {

ConnectorSection::ConnectorSection(int step, std::vector<std::string> data)
    : ConnectorSection("", step, std::move(data)) {}

ConnectorSection::ConnectorSection(std::string elset, int step, std::vector<std::string> data)
    : BindingConstraint("CONNECTOR SECTION", std::move(elset), step, std::move(data)) {}

std::string ConnectorSection::summary() const { return "data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

