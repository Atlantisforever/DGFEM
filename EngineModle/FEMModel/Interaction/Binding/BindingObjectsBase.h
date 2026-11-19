#pragma once
#include "../InteractionObject.h"
namespace DGFEM {
class BindingConstraint : public InteractionObject {
public:
    BindingConstraint(std::string keyword, std::string name, int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;
};
}
