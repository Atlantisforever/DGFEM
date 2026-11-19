#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactOutput final : public InteractionObject {
public:
    ContactOutput(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
