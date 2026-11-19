#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class DistributingCoupling final : public BindingConstraint {
public:
    DistributingCoupling(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
