#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class Friction final : public InteractionObject {
public:
    Friction(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
