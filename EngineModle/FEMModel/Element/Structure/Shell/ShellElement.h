#pragma once

#include "../../../../../Core/Element.h"

#include <string>
#include <vector>

namespace DGFEM {

// 壳单元抽象基类：所有 Abaqus S* 壳单元共享的骨架（继承体系中间层）
//
// 职责：
//   - 固定壳的类别(Shell)与中面维度(2)，节点坐标可为任意 3D 曲面
//   - 提供 3D 空间中面面积 surfaceArea()：以质心为扇心做三角剖分 + 叉积求和，
//     对平面及轻微翘曲的四边形都稳定（质量装配、特征长度均依赖它）
//   - 提供壳截面厚度访问 sectionThickness()（从 Section 动态转换为 ShellSection）
//   - 统一沙漏控制开关（缩减积分壳如 S4R 需沙漏控制抑制零能模式）
//
// 具体壳单元（S4R 等）从本类派生，只需给出积分方案与 VTK 类型。
class ShellElement : public Element {
public:
    ShellElement(int id, std::string type, const std::vector<int>& nodeIds);

    Category category() const override { return Category::Shell; }
    int dimension() const override { return 2; }

    // 中面面积：coords 布局 [3*a+c]，对任意平面多边形（含翘曲四边形）有效
    double surfaceArea(const double* coords) const;

    // 从 Section 读取壳厚（非壳截面返回 1.0）
    double sectionThickness() const;

    bool hourglassControl() const { return hourglassControl_; }
    void setHourglassControl(bool on) { hourglassControl_ = on; }

protected:
    bool hourglassControl_ = true;   // 缩减积分壳默认开启沙漏控制
};

} // namespace DGFEM
