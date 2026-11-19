#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorDamping final : public BindingConstraint {
public:
    ConnectorDamping(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
