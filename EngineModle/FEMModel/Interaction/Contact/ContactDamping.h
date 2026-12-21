#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactDamping final : public InteractionObject {
public:
    ContactDamping(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
