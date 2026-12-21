#pragma once

#include <string>
#include <utility>

namespace DGFEM {

// 接触基类：阶段五才实现具体算法（罚函数接触、摩擦等）
// 阶段一仅建立基类接口，保证后续接触模块有挂接点
class Contact {
public:
    explicit Contact(std::string name) : name_(std::move(name)) {}
    virtual ~Contact() = default;

    const std::string& name() const { return name_; }
    virtual std::string kind() const = 0;

    // 接触搜索与接触力接口（阶段五填充）
    virtual void search() {}
    virtual void applyForces() {}

private:
    std::string name_;
};

} // namespace DGFEM


