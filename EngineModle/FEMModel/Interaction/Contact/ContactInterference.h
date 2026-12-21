#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactInterference final : public InteractionObject {
public:
    ContactInterference(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
