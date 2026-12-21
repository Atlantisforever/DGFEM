#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class DamageInitiation final : public InteractionObject {
public:
    DamageInitiation(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
