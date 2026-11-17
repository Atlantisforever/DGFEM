#pragma once

#include "../../../../Core/Element.h"

#include <string>
#include <vector>

namespace DGFEM {

// 通用参数化单元：用「节点数 + 空间维数 + 类别 + VTK 类型 + 高斯点数」描述一类单元。
// 无数据成员：构造参数直接传给顶层基类 Element 保存。
//
// 这是工厂兜底与泛化的核心：Abaqus 的 S3(3节点壳)、C3D8(8节点实体)、
// C3D4(4节点四面体)、C3D6(6节点楔形)、B31(2节点梁)、CPS3/CPE3(3节点三角形)、
// CPS6/CPE6(6节点二次三角形)、CPS8/CPE8(8节点二次四边形) 等，
// 都可由本类以不同构造参数实例化，无需为每种类型各写一个类。
//
// 力学计算不是第一阶段目标；这里给出：
//   - 正确的维度 / 类别 / VTK 输出类型（保证网格能被正确显示与检验）
//   - 基于「节点坐标包围盒」的特征长度（供时间步估计）
//   - 基于多边形/多面体近似面积的集中质量（rho * t * A / n）
//   - 可配置数量的积分点，材料状态内聚于 MaterialPointState（为后续本构接入留接口）
class GenericElement : public Element {
public:
    GenericElement(int id, std::string type, const std::vector<int>& nodeIds,
                   int dimension, Category category, int vtkType, int numGauss = 1);

    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    void lumpedMass(double density, double thickness,
                    const double* coords, double* out) const override;

    // 近似面积（2D/壳）：按节点多边形 shoelace 公式在最跨度平面上投影
    double approximateArea(const double* coords) const;

    // NOTE: Reserved section for future data members — add related content here.
    // (Currently empty by design: all data lives in the top-level base class Element.)
};

} // namespace DGFEM
