#pragma once

#include "Binding/RigidBody.h"
#include <memory>

#include <string>
#include <map>
#include <utility>
#include <vector>

namespace DGFEM {
class ContactLaw;

class InteractionObject {
public:
    InteractionObject(std::string keyword, std::string name, int stepIndex,
                      std::vector<std::string> data)
        : keyword_(std::move(keyword)), name_(std::move(name)),
          stepIndex_(stepIndex), data_(std::move(data)) {}
    virtual ~InteractionObject() = default;
    // 由约束自身解析目标。普通接触、表面定义不生成刚体。
    virtual std::unique_ptr<RigidBody> makeRigid(FemModle&) const { return nullptr; }
    // 由接触属性子关键字填写本接触对的运行参数，其他交互对象无需参与。
    virtual void configureContact(ContactLaw&) const {}
    const std::string& keyword() const { return keyword_; }
    const std::string& name() const { return name_; }
    int stepIndex() const { return stepIndex_; }
    const std::vector<std::string>& data() const { return data_; }
    void setOptions(const std::map<std::string,std::string>& opts) { opts_ = opts; }
    bool hasOption(const std::string& key) const { return opts_.count(key)!=0; }
    const std::map<std::string,std::string>& options() const noexcept { return opts_; }
    std::string option(const std::string& key) const {
        const auto it = opts_.find(key);
        return it == opts_.end() ? "" : it->second;
    }
    virtual const char* category() const = 0;
    virtual std::string summary() const = 0;

private:
    std::map<std::string,std::string> opts_; // 关键字参数，包括接触算法、权重及输出集合
    std::string keyword_;
    std::string name_;
    int stepIndex_ = -1;
    std::vector<std::string> data_;
};

} // namespace DGFEM
