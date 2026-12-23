#pragma once

#include "../InteractionObject.h"
#include "ContactLaw.h"

namespace DGFEM {

class Friction final : public InteractionObject {
public:
    void configureContact(ContactLaw& law) const override { law.friction(*this); }
    Friction(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
