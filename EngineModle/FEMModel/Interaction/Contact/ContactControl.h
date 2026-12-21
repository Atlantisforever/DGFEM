#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactControl final : public InteractionObject {
public:
    ContactControl(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
