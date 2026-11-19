#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorSection final : public BindingConstraint {
public:
    ConnectorSection(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
