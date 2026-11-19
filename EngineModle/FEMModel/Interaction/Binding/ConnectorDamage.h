#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorDamage final : public BindingConstraint {
public:
    ConnectorDamage(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
