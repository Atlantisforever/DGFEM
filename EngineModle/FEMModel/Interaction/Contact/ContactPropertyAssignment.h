#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactPropertyAssignment final : public InteractionObject {
public:
    ContactPropertyAssignment(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
