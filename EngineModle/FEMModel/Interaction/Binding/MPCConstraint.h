#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class MPCConstraint final : public BindingConstraint {
public:
    MPCConstraint(int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
