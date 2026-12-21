#pragma once

#include "../InteractionObject.h"

namespace DGFEM {

class Instance;

class Surface final : public InteractionObject {
public:
    Surface(std::string name, std::string type, int step, std::vector<std::string> data);
    const char* category() const override;
    std::string summary() const override;
    const std::string& type() const { return type_; }
    void setScope(const Instance* instance, std::string partName) {
        instance_ = instance;
        partName_ = std::move(partName);
    }
    const Instance* instance() const { return instance_; }
    const std::string& partName() const { return partName_; }
private:
    std::string type_;
    const Instance* instance_ = nullptr;
    std::string partName_;
};

} // namespace DGFEM
