#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ClearanceDefinition final : public InteractionObject {
public:
    ClearanceDefinition(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
