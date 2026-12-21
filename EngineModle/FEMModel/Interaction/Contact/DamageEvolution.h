#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class DamageEvolution final : public InteractionObject {
public:
    DamageEvolution(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
