#pragma once

#include <string>
#include <utility>

namespace DGFEM {
class VariableMassScaling;

class MassScaling {
public:
    MassScaling(std::string elset, std::string type)
        : elset_(std::move(elset)), type_(std::move(type)) {}
    virtual ~MassScaling();

    const std::string& elset() const { return elset_; }
    const std::string& type() const { return type_; }
    virtual std::string summary() const = 0;
    virtual const VariableMassScaling* variable() const { return nullptr; }

protected:
    std::string elset_;
    std::string type_;
};

} // namespace DGFEM
