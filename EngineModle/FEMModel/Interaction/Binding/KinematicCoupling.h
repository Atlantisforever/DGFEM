#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class KinematicCoupling final : public BindingConstraint {
public:
    KinematicCoupling(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
