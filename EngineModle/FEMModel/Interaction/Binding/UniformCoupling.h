#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class UniformCoupling final : public BindingConstraint {
public:
    UniformCoupling(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
