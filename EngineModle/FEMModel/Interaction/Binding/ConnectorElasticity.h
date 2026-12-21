#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorElasticity final : public BindingConstraint {
public:
    ConnectorElasticity(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
