#pragma once

#include <array>
#include <memory>
#include <optional>
#include <vector>

namespace DGFEM {

class Element;
class Material;

// 材料积分点状态（顶层核心类）：描述「本积分点的数值」及其与单元、材料的归属关系
//
// 多态设计：带虚析构，塑性/损伤等扩展状态类从此派生。
// 状态由顶层基类 Element 统一持有（Element::integrationPoints_），派生单元类不再存储任何数据；
// Element::integrationPoints() 提供多态指针视图。
//
// 数值内聚存储：每个积分点独立持有自己的应变/应力分量与历史变量。
//
// 几何/积分信息（随积分点状态保存）：
//   detJ_            雅可比行列式（映射 |J|，质量/刚度积分的缩放因子）
//   naturalCoords_   自然坐标 (xi, eta, zeta)，未用分量置 0
//   weight_          高斯积分权重
//
// 双向绑定：
//   MaterialPointState -> Element  : element_（回程，Element::integrationPoints()[g] 指回来）
//   MaterialPointState -> Material : material_（本点所用的本构，模型持有）
//   归属链：MaterialPointState -> Element -> Part -> Instance -> Assembly；
//   生命周期由 Element 决定，Part/Instance 释放时随之失效。
class MaterialPointState {
public:
    static constexpr int kNumStrainComps = 6;   // 3D 预留 6 分量；平面/壳问题用前 3 个
    static constexpr int kNumStressComps = 6;
    static constexpr int kNumPlaneComps  = 3;   // {e11, e22, 2e12} / {s11, s22, s12}

    MaterialPointState() = default;
    // 多态根：派生类（塑性状态、损伤状态等）经基类指针删除
    virtual ~MaterialPointState() = default;
    // 积分点状态含有 Element/Material 非拥有回指针。禁止默认拷贝，
    // 避免复制后仍指向原单元或原积分点的悬空/错误归属。
    MaterialPointState(const MaterialPointState&) = delete;
    MaterialPointState& operator=(const MaterialPointState&) = delete;

    // 派生类标识（供需要时经 dynamic_cast 之外的轻量路径区分状态种类）
    virtual const char* stateKind() const { return "MaterialPointState"; }
    virtual std::optional<double> equivalentPlasticStrain() const { return std::nullopt; }
    virtual std::optional<double> yieldStress() const { return std::nullopt; }
    // 已提交增量的单位当前体积塑性耗散功率，尚未乘转热系数。
    virtual double plasticPower() const { return 0.; }
    virtual std::optional<double> plasticEnergy() const { return std::nullopt; }
    virtual std::optional<std::array<double,6>> plasticStrain() const { return std::nullopt; }

    // 分配历史变量存储（数量由材料约定）；重复调用按新尺寸清零重建
    void setHistorySize(int n) { history_.assign(n > 0 ? static_cast<size_t>(n) : size_t{0}, 0.0); }

    // ---- 双向绑定 ----
    Element* element() const { return element_; }
    void     setOwner(Element* e, int localIndex) { element_ = e; localIndex_ = localIndex; }
    int      localIndex() const { return localIndex_; }
    bool     bindingMatches(const Element* e, int localIndex) const {
        return element_ == e && localIndex_ == localIndex;
    }

    const Material* material() const { return material_; }
    void            setMaterial(const Material* m) { material_ = m; }

    // 经材料工厂创建同类型试算点，复制本点已提交的数值与归属。
    std::unique_ptr<MaterialPointState> makeTrial() const;
    // 提交由本点创建的试算状态。从属关系和积分点地址保持不变。
    void commitTrial(MaterialPointState& trial) noexcept;

    // ---- 几何 / 积分信息 ----
    double detJ() const { return detJ_; }
    void   setDetJ(double v) { detJ_ = v; }
    double weight() const { return weight_; }
    void   setWeight(double w) { weight_ = w; }
    // 自然坐标 (xi, eta, zeta)，低维单元未用分量置 0
    const std::array<double, 3>& naturalCoords() const { return naturalCoords_; }
    void setNaturalCoords(double xi, double eta, double zeta = 0.0) {
        naturalCoords_ = {xi, eta, zeta};
    }

    // ---- 应变 ----
    double  strain(int c) const { return strain_[static_cast<size_t>(c)]; }
    void    setStrain(int c, double v) { strain_[static_cast<size_t>(c)] = v; }
    void    setStrain(const double* e3);                 // 平面 3 分量整体写入
    void    strainTo(double* out3) const;                // 读出到 3 分量缓冲

    // ---- 应力 ----
    double  stress(int c) const { return stress_[static_cast<size_t>(c)]; }
    void    setStress(int c, double v) { stress_[static_cast<size_t>(c)] = v; }
    void    setStress(const double* s3);
    void    stressTo(double* out3) const;

    // ---- 历史变量（塑性/损伤/超弹性等阶段使用，含义由材料自行约定）----
    double*       history()       { return history_.data(); }
    const double* history() const { return history_.data(); }
    int           historySize() const { return static_cast<int>(history_.size()); }
    // 本增量单位当前体积的塑性功，随试算状态提交或回滚。
    double plasticWorkIncrement() const { return plasticWorkIncrement_; }
    void setPlasticWorkIncrement(double value) { plasticWorkIncrement_ = value; }

    // 清空本积分点的应变/应力/历史变量
    void clear();

    virtual double vonMises() const;

protected:
    // 有独立成员的派生状态在此复制和提交其附加数据。
    virtual void copyExtra(const MaterialPointState&) {}
    virtual void commitExtra(MaterialPointState&) noexcept {}

private:
    // 应变分量（本积分点）：Vector 预留 6 个分量位置（kNumStrainComps）
    std::vector<double> strain_ = std::vector<double>(kNumStrainComps, 0.0);
    // 应力分量（本积分点）：Vector 预留 6 个分量位置（kNumStressComps）
    std::vector<double> stress_ = std::vector<double>(kNumStressComps, 0.0);
    std::vector<double> history_;                    // 历史变量（本积分点）
    double plasticWorkIncrement_ = 0.0; // 仅本次更新产生的单位体积塑性功

    // 类间联络。分配积分点时由 Element::allocateIntegrationPoints() 建立。
    Element*        element_  = nullptr;   // 非拥有回指，持有本积分点的单元
    const Material* material_ = nullptr;   // 非拥有引用，模型持有的本构材料，与单元截面一致
    int             localIndex_ = -1;      // 本点在 element_->integrationPoints() 中的下标

    double detJ_ = 0.0;                    // 雅可比行列式 |J|
    std::array<double, 3> naturalCoords_ = {0.0, 0.0, 0.0};   // 积分点自然坐标
    double weight_ = 0.0;                  // 高斯权重
};

} // namespace DGFEM


