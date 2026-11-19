#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class GeneralContact final : public InteractionObject {
public:
    GeneralContact(std::string op, int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;
private:
    std::string op_;
};

} // namespace DGFEM
