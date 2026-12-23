#pragma once

#include "../../Core/Section.h"

#include <string>
#include <utility>

namespace DGFEM {

// 实体截面：*SOLID SECTION，关联材料名 + 厚度（平面问题）
class SolidSection : public Section {
public:
    std::unique_ptr<Section> clone() const override { return std::make_unique<SolidSection>(*this); }

    SolidSection(std::string elsetName, std::string materialName, double thickness);

    std::string kind() const override { return "SOLID SECTION"; }

    const std::string& elsetName() const override { return elsetName_; }
    const std::string& materialName() const override { return materialName_; }
    double thickness() const override { return thickness_; }
    bool secondOrder() const override { return second_; }
    void setOrder(bool second) { second_ = second; }
    void setControl(std::string name) { control_ = std::move(name); }
    const std::string& control() const { return control_; }
    void setThickness(double t) { thickness_ = t; }

private:
    bool second_ = true; // 一阶取增量末构形，二阶取中点构形
    std::string control_; // *SECTION CONTROLS 名称，随实例截面深拷贝
    std::string elsetName_;
    std::string materialName_;
    double thickness_ = 1.0;
};

} // namespace DGFEM


