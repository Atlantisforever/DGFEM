#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorFriction final : public BindingConstraint {
public:
    ConnectorFriction(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
