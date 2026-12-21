#pragma once

#include <string>
#include <utility>

namespace DGFEM {

class OutputFilter {
public:
    OutputFilter(std::string name, std::string type)
        : name_(std::move(name)), type_(std::move(type)) {}
    virtual ~OutputFilter();

    const std::string& name() const { return name_; }
    const std::string& type() const { return type_; }
    virtual std::string summary() const = 0;

protected:
    std::string name_;
    std::string type_;
};

} // namespace DGFEM
