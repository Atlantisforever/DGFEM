#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class SurfaceInteraction final : public InteractionObject {
public:
    SurfaceInteraction(std::string name, int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
