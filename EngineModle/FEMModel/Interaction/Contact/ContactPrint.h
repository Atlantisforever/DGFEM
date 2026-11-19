#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactPrint final : public InteractionObject {
public:
    ContactPrint(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
