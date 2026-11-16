#pragma once

#include <string>
#include <utility>

namespace DGFEM {

// 截面基类：存放模型截面属性（对应 Abaqus *SECTION 家族）
class Section {
public:
    explicit Section(std::string name) : name_(std::move(name)) {}
    virtual ~Section() = default;

    const std::string& name() const { return name_; }
    virtual std::string kind() const = 0;

private:
    std::string name_;
};

// 实体截面：*SOLID SECTION，关联材料名 + 厚度（平面问题）
class SolidSection : public Section {
public:
    SolidSection(std::string elsetName, std::string materialName, double thickness);

    std::string kind() const override { return "SOLID SECTION"; }

    const std::string& elsetName() const { return elsetName_; }
    const std::string& materialName() const { return materialName_; }
    double thickness() const { return thickness_; }
    void setThickness(double t) { thickness_ = t; }

private:
    std::string elsetName_;
    std::string materialName_;
    double thickness_ = 1.0;
};

} // namespace DGFEM
