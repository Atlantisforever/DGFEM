#pragma once

#include "../../Core/Section.h"

#include <string>
#include <utility>

namespace DGFEM {

// 表面截面：*SURFACE SECTION
//
// 用于面单元（如 SFM3D4R 这类没有厚度的表面单元）。Abaqus 的这个关键字
// 只给作用范围 ELSET，没有材料名、没有厚度数据行，因此这里只保存集合名，
// materialName() 恒为空——单元的材料来自其自身定义，与壳/实体不同。
class SurfaceSection : public Section {
public:
    std::unique_ptr<Section> clone() const override { return std::make_unique<SurfaceSection>(*this); }

    explicit SurfaceSection(std::string elsetName)
        : Section("SURFACE SECTION"), elsetName_(std::move(elsetName)) {}

    std::string kind() const override { return "SURFACE SECTION"; }

    const std::string& elsetName() const override { return elsetName_; }

    // 面单元截面没有 MATERIAL= 参数，返回空字符串（调用方据此跳过材料解析）
    const std::string& materialName() const override { return materialName_; }

private:
    std::string elsetName_;
    std::string materialName_;   // 恒为空，满足基类接口
};

} // namespace DGFEM
