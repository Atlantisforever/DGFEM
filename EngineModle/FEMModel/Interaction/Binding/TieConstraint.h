#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class TieConstraint final : public BindingConstraint {
public:
    TieConstraint(std::string name, int step, std::vector<std::string> data);
    
    std::string summary() const override;

};

} // namespace DGFEM
