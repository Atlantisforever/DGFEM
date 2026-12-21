#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class CouplingConstraint final : public BindingConstraint {
public:
    CouplingConstraint(std::string name, int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
