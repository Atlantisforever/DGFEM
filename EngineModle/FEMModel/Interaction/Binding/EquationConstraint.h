#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class EquationConstraint final : public BindingConstraint {
public:
    EquationConstraint(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
