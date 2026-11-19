#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactInclusion final : public InteractionObject {
public:
    ContactInclusion(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
