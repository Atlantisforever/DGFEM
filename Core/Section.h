#pragma once

#include <string>
#include <utility>

namespace DGFEM {

// 截面基类：存放模型截面属性（对应 Abaqus *SECTION 家族）
// 派生类放在 section/ 文件夹内：
//   SolidSection（*SOLID SECTION）、ShellSection（*SHELL SECTION）、
//   BeamSection（*BEAM SECTION）
class Section {
public:
    explicit Section(std::string name) : name_(std::move(name)) {}
    virtual ~Section() = default;

    const std::string& name() const { return name_; }
    virtual std::string kind() const = 0;

private:
    std::string name_;
};

} // namespace DGFEM
