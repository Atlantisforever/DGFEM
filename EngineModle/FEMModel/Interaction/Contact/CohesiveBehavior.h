#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class CohesiveBehavior final : public InteractionObject {
public:
    CohesiveBehavior(int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;

};

} // namespace DGFEM
