#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactMassScaling final : public InteractionObject {
public:
    ContactMassScaling(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
