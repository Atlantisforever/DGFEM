#pragma once

#include "../../../../Core/Element.h"
#include "../../Materials/IntegrationPointState/MaterialPointState.h"

#include <array>
#include <string>
#include <vector>

namespace DGFEM {

// 二维四节点双线性四边形单元（平面应力，实体单元分支）
// 节点顺序: 1:(-1,-1) 2:(1,-1) 3:(1,1) 4:(-1,1)，逆时针
//
// 从 Element 派生，实现继承接口的全部纯虚方法；工厂 createElementByType
// 对 CPS4/CPE4 等 4 节点平面实体四边形返回本类型；
// 4 节点壳 S4/S4R 现由专门的 S4R 壳单元类承载（缩减积分口径不同）。
class Q4 : public Element {
public:
    static constexpr int kNumNodes = 4;
    static constexpr int kNumGauss = 4;   // 2x2 完全积分
    static constexpr int kDim      = 2;

    Q4(int id, const std::vector<int>& nodeIds, std::string type = "CPS4");

    Q4(const Q4&) = delete;
    Q4& operator=(const Q4&) = delete;

    // ---- 继承接口（多态）----
    Category category() const override { return Category::Solid; }
    int dimension() const override { return kDim; }
    int vtkType() const override { return 9; }   // VTK_QUAD
    void initializeIntegrationPoints(const Material& mat) override;

    // ---- 形函数与自然坐标导数 ----
    static std::array<double, kNumNodes> shape(double xi, double eta);
    static std::array<std::array<double, kDim>, kNumNodes> dShape(double xi, double eta);

    // ---- 2x2 高斯积分点与权重 ----
    static const std::array<std::array<double, kDim>, kNumGauss>& gaussPoints();
    static const std::array<double, kNumGauss>& gaussWeights();

    // ---- 几何映射 ----
    struct Jacobian {
        std::array<std::array<double, kDim>, kDim> J{};
        double det = 0.0;
    };
    static Jacobian jacobian(double xi, double eta, const double* coords);
    static std::array<std::array<double, 2 * kNumNodes>, 3> bMatrix(
        double xi, double eta, const double* coords);

    // ---- 继承的几何接口 ----
    double area(const double* coords) const;
    double characteristicLength(const double* coords) const override;
    void lumpedMass(double density, double thickness,
                    const double* coords, double* out) const override;

private:
    std::array<std::vector<double>, MaterialPointState::kNumStrainComps> strain_;
    std::array<std::vector<double>, MaterialPointState::kNumStressComps> stress_;
    std::vector<double> history_;
    std::vector<MaterialPointState> states_;
};

} // namespace DGFEM
