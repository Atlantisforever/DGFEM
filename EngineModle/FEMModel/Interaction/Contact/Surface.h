#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class Surface final : public InteractionObject {
public:
    Surface(std::string name, std::string type, int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;
    const std::string& type() const { return type_; }
private:
    std::string type_;
};

} // namespace DGFEM
