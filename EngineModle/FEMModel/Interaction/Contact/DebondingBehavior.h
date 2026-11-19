#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class DebondingBehavior final : public InteractionObject {
public:
    DebondingBehavior(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
