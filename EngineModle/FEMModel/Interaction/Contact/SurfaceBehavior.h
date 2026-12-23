#pragma once

#include "../InteractionObject.h"
#include "ContactLaw.h"

namespace DGFEM {

class SurfaceBehavior final : public InteractionObject {
public:
    void configureContact(ContactLaw& law) const override { law.normal(*this); }
    SurfaceBehavior(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
