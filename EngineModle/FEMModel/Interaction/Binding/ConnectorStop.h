#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorStop final : public BindingConstraint {
public:
    ConnectorStop(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
