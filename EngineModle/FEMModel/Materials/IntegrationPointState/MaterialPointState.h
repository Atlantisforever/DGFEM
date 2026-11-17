#pragma once

#include <array>

namespace DGFEM {

class Element;
class Material;

// 材料积分点状态基类：既描述「本积分点的数值视图」，也描述它与单元、材料的归属关系
//
// 多态设计（任务要求）：带虚析构，塑性/损伤等扩展状态类从此派生，
// 单元内经 std::vector<MaterialPointState*> 统一持有。
//
// 数值仍是视图（分量主序 SoA）：
//   strain_[c] / stress_[c] 指向所属单元内第 c 分量的连续数组，[0] 即本积分点，
//   +1 即下一个积分点，便于按分量整段向量化。
//
// 几何/积分信息（任务要求随积分点状态保存）：
//   detJ_            雅可比行列式（映射 |J|，质量/刚度积分的缩放因子）
//   naturalCoords_   自然坐标 (xi, eta, zeta)，未用分量置 0
//   weight_          高斯积分权重
//
// 双向绑定：
//   MaterialPointState -> Element  : element_（回程，Element::integrationPoints()[g] 指回来）
//   MaterialPointState -> Material : material_（本点所用的本构）
//
// 注意：视图有效期由所属单元保证。元素重新 initializeIntegrationPoints() 后
// 旧指针失效，不可跨该调用保存 MaterialPointState*。
class MaterialPointState {
public:
    static constexpr int kNumStrainComps = 6;   // {e11, e22, 2e12}
    static constexpr int kNumStressComps = 6;   // {s11, s22, s12}

    MaterialPointState() = default;
    // 多态根：派生类（塑性状态、损伤状态等）经基类指针删除
    virtual ~MaterialPointState() = default;
    MaterialPointState(const MaterialPointState&) = default;
    MaterialPointState& operator=(const MaterialPointState&) = default;

    // 派生类标识（供需要时经 dynamic_cast 之外的轻量路径区分状态种类）
    virtual const char* stateKind() const { return "MaterialPointState"; }

    // strainComps[c] / stressComps[c] 必须已定位到本积分点（即数组基址 + ip）
    void bind(double* const strainComps[kNumStrainComps],
              double* const stressComps[kNumStressComps],
              double* history, int numHistory);

    bool valid() const { return strain_[0] != nullptr; }

    // ---- 双向绑定 ----
    Element* element() const { return element_; }
    void     setOwner(Element* e, int localIndex) { element_ = e; localIndex_ = localIndex; }
    int      localIndex() const { return localIndex_; }

    const Material* material() const { return material_; }
    void            setMaterial(const Material* m) { material_ = m; }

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
    double  strain(int c) const { return strain_[c][0]; }
    void    setStrain(int c, double v) { strain_[c][0] = v; }
    void    setStrain(const double* e3);                 // 3 分量整体写入
    void    strainTo(double* out3) const;                // 读出到 3 分量缓冲
    double*       strainComponent(int c)       { return strain_[c]; }
    const double* strainComponent(int c) const { return strain_[c]; }

    // ---- 应力 ----
    double  stress(int c) const { return stress_[c][0]; }
    void    setStress(int c, double v) { stress_[c][0] = v; }
    void    setStress(const double* s3);
    void    stressTo(double* out3) const;
    double*       stressComponent(int c)       { return stress_[c]; }
    const double* stressComponent(int c) const { return stress_[c]; }

    // ---- 历史变量（塑性/损伤阶段使用，含义由材料自行约定）----
    double*       history()       { return history_; }
    const double* history() const { return history_; }
    int           historySize() const { return numHistory_; }

    // 只清空本积分点（元素 initializeIntegrationPoints 用整段 assign，不逐点清）
    void clear();

    double vonMises() const;

private:
    double* strain_[kNumStrainComps] = {nullptr, nullptr, nullptr};
    double* stress_[kNumStressComps] = {nullptr, nullptr, nullptr};
    double* history_ = nullptr;
    int     numHistory_ = 0;

    Element*        element_  = nullptr;   // 回程：所属单元
    const Material* material_ = nullptr;   // 本点所用本构
    int             localIndex_ = -1;      // 单元内积分点号

    double detJ_ = 0.0;                    // 雅可比行列式 |J|
    std::array<double, 3> naturalCoords_ = {0.0, 0.0, 0.0};   // 积分点自然坐标
    double weight_ = 0.0;                  // 高斯权重
};

} // namespace DGFEM
