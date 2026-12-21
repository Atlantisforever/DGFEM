#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class ConnectorLock final : public BindingConstraint {
public:
    ConnectorLock(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
