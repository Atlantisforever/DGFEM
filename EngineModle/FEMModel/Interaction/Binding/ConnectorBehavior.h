#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorBehavior final : public BindingConstraint {
public:
    ConnectorBehavior(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
