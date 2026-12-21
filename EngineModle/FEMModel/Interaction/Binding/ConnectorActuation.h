#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorActuation final : public BindingConstraint {
public:
    ConnectorActuation(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
