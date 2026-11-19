#pragma once

#include "../../Generic/GenericElement.h"

#include <string>
#include <vector>

namespace DGFEM {

// 壳单元抽象基类：所有 Abaqus S* 壳单元共享的骨架（继承体系中间层）
//
// 无数据成员（hourglassControl_、category、dimension 等全部在顶层基类 Element）。
//
// 职责（纯行为）：
//   - 固定壳的类别(Shell)与中面维度(2)，节点坐标可为任意 3D 曲面
//   - 提供 3D 空间中面面积 surfaceArea()：以质心为扇心做三角剖分 + 叉积求和，
//     对平面及轻微翘曲的四边形都稳定（质量装配、特征长度均依赖它）
//   - 提供壳截面厚度访问 sectionThickness()（从 Section 动态转换为 ShellSection）
//
// 具体壳单元（S4R 等）从本类派生，只需经构造函数把积分方案参数传给顶层基类。
class ShellElement : public GenericElement {
public:
    // vtkType / numGaussPoints / reducedIntegration 经此传给顶层基类
    ShellElement(int id, std::string type, const std::vector<int>& nodeIds,
                 int vtkType, int numGaussPoints, bool reducedIntegration = false);

    // 中面面积：coords 布局 [3*a+c]，对任意平面多边形（含翘曲四边形）有效
    double surfaceArea(const double* coords) const;

    // 从 Section 读取壳厚（非壳截面返回 1.0）
    double sectionThickness() const;

    // NOTE: Reserved section for future data members — add related content here.
    // (Currently empty by design: all data lives in the top-level base class Element.)
};

} // namespace DGFEM


