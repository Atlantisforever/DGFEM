#pragma once

#include "../../../Core/Element.h"
#include "../../../Materials/IntegrationPointState/MaterialPointState.h"

#include <array>
#include <string>
#include <vector>

namespace DGFEM {

// 二维四节点双线性四边形单元（平面应力，实体单元分支）
// 节点顺序: 1:(-1,-1) 2:(1,-1) 3:(1,1) 4:(-1,1)，逆时针
//
// 节点关系由基类 Element 维护（nodeIds_ / nodes_ / integrationPoints_），
// 本类只负责两件事：
//   1) 4 个积分点对象的存储与初始化（分量主序 SoA，同分量跨积分点连续）；
//   2) Q4 的形函数、雅可比、B 矩阵、面积与集中质量。
class Q4 : public Element {
public:
    static constexpr int kNumNodes = 4;
    static constexpr int kNumGauss = 4;   // 2x2 完全积分
    static constexpr int kDim      = 2;

    Q4(int id, const std::vector<int>& nodeIds, std::string type = "CPS4");

    // 禁止拷贝：integrationPoints_ 与 ip->element() 都指向本对象内部数组，
    // 拷贝只会得到一批指向旧对象的悬空指针
    Q4(const Q4&) = delete;
    Q4& operator=(const Q4&) = delete;

    Category category() const override { return Category::Solid; }
    int dimension() const override { return kDim; }

    // 分配 SoA 数组 -> 连续生成 4 个积分点对象 -> 绑定视图 -> 登记指针
    void initializeIntegrationPoints(const Material& mat) override;

    // ---- 形函数与自然坐标导数 ----
    static std::array<double, kNumNodes> shape(double xi, double eta);
    static std::array<std::array<double, kDim>, kNumNodes> dShape(double xi, double eta);

    // ---- 2x2 高斯积分点与权重 ----
    static const std::array<std::array<double, kDim>, kNumGauss>& gaussPoints();
    static const std::array<double, kNumGauss>& gaussWeights();

    // ---- 几何映射 ----
    // coords 布局 [3*a + c]：a 为局部节点号，c = x/y/z（z 可缺省）
    struct Jacobian {
        std::array<std::array<double, kDim>, kDim> J{};
        double det = 0.0;
    };
    static Jacobian jacobian(double xi, double eta, const double* coords);

    // 应变-位移矩阵（3 x 2*kNumNodes，平面应力 Voigt 记号）
    static std::array<std::array<double, 2 * kNumNodes>, 3> bMatrix(
        double xi, double eta, const double* coords);

    // ---- 单元几何量 ----
    double area(const double* coords) const;
    double characteristicLength(const double* coords) const override;
    void   lumpedMass(double density, double thickness,
                      const double* coords, double* out) const override;

private:
    std::array<std::vector<double>, MaterialPointState::kNumStrainComps> strain_;
    std::array<std::vector<double>, MaterialPointState::kNumStressComps> stress_;
    std::vector<double> history_;
    std::vector<MaterialPointState> states_;   // 积分点对象本体，连续存放
};

} // namespace DGFEM
