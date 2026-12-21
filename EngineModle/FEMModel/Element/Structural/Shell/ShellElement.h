#pragma once

#include "../../Generic/GenericElement.h"

#include <cstddef>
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

    ContactFace contactFace(const std::string& label) const override;
    void initializeIntegrationPoints(const Material& mat) override;

    // 中面面积：coords 布局 [3*a+c]，对任意平面多边形（含翘曲四边形）有效
    double surfaceArea(const double* coords) const;

    // 无位置参数时返回均匀截面厚度；节点厚度场下返回单元中心插值值。
    double sectionThickness() const;

    // 使用 *SHELL SECTION 的节点厚度选项时，按壳单元形函数插值；
    // 均匀厚度截面直接返回 Section 厚度。
    double thicknessAt(double xi, double eta) const;
    double thicknessAtIntegrationPoint(int gaussPointIndex) const;
    std::vector<double> layerThicknessesAtIntegrationPoint(int gaussPointIndex) const;

protected:
    // 黏性修正之后，仅对一分四生成的三、四节点壳应用等级补偿。
    double shellTimeInc(double dt, double* rawDt) const;
};

} // namespace DGFEM


