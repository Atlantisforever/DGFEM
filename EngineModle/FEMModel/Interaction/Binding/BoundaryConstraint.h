#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class BoundaryConstraint final : public BindingConstraint {
public:
    BoundaryConstraint(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
