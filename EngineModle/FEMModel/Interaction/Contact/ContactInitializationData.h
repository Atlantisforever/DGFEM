#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class ContactInitializationData final : public InteractionObject {
public:
    ContactInitializationData(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
