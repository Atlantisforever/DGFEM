#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class SurfaceBehavior final : public InteractionObject {
public:
    SurfaceBehavior(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
