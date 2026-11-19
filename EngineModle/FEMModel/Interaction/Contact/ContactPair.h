#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactPair final : public InteractionObject {
public:
    ContactPair(std::string interaction, int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;
private:
    std::string interaction_;
};

} // namespace DGFEM
