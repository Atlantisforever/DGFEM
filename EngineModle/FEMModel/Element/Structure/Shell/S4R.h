#pragma once

#include "ShellElement.h"
#include "../../../Materials/IntegrationPointState/MaterialPointState.h"

#include <array>
#include <string>
#include <vector>

namespace DGFEM {

// 四节点四边形壳单元 S4R
// Abaqus: 4-node doubly curved shell, reduced integration (R),
//         hourglass control, finite membrane strains.
//
// 关键点：
//   - "R" = Reduced integration：仅 1 个高斯点，位于中面中心 (xi,eta)=(0,0)，
//     权重 4.0；配合沙漏控制抑制零能沙漏模式。这是 S4R 与 S4(2x2 全积分)
//     的本质区别，也是之前 GenericElement 兜底算错的地方（曾给 4 个高斯点）。
//   - 中面维度 2、类别 Shell、VTK_QUAD(9)；节点坐标可为任意 3D 曲面。
//   - 面积用 ShellElement::surfaceArea()（3D 叉积口径），质量装配更准确。
//   - 通过 reduced 构造参数可复用本类表示 S4（全积分 2x2），体现泛化。
class S4R : public ShellElement {
public:
    static constexpr int kNumNodes        = 4;
    static constexpr int kNumGaussReduced = 1;   // S4R：中心 1 点缩减积分
    static constexpr int kNumGaussFull    = 4;   // S4 ：2x2 完全积分

    S4R(int id, const std::vector<int>& nodeIds,
        std::string type = "S4R", bool reduced = true);

    S4R(const S4R&) = delete;
    S4R& operator=(const S4R&) = delete;

    // ---- 多态接口 ----
    int vtkType() const override { return 9; }   // VTK_QUAD
    bool reducedIntegration() const override { return reduced_; }
    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    void lumpedMass(double density, double thickness,
                    const double* coords, double* out) const override;

    // ---- S4R 专属 ----
    int numGauss() const { return numGauss_; }
    static std::array<double, 2> reducedGaussPoint() { return {{0.0, 0.0}}; }
    static double reducedGaussWeight() { return 4.0; }

    // 沙漏控制刚度（量纲估计，预留给求解阶段）
    double hourglassStiffness(double youngModulus, double thickness) const;

    // 双线性形函数，节点序 1:(-1,-1) 2:(1,-1) 3:(1,1) 4:(-1,1)
    static std::array<double, kNumNodes> shape(double xi, double eta);

private:
    bool reduced_;
    int  numGauss_;

    std::array<std::vector<double>, MaterialPointState::kNumStrainComps> strain_;
    std::array<std::vector<double>, MaterialPointState::kNumStressComps> stress_;
    std::vector<double> history_;
    std::vector<MaterialPointState> states_;
};

} // namespace DGFEM
