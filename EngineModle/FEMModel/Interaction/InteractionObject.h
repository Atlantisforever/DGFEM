#pragma once

#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

class InteractionObject {
public:
    InteractionObject(std::string keyword, std::string name, int stepIndex,
                      std::vector<std::string> data)
        : keyword_(std::move(keyword)), name_(std::move(name)),
          stepIndex_(stepIndex), data_(std::move(data)) {}
    virtual ~InteractionObject() = default;
    const std::string& keyword() const { return keyword_; }
    const std::string& name() const { return name_; }
    int stepIndex() const { return stepIndex_; }
    const std::vector<std::string>& data() const { return data_; }
    virtual const char* category() const = 0;
    virtual std::string summary() const = 0;

private:
    std::string keyword_;
    std::string name_;
    int stepIndex_ = -1;
    std::vector<std::string> data_;
};

} // namespace DGFEM
