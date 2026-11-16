#pragma once

#include <string>
#include <array>
#include <utility>

namespace DGFEM {

class MaterialPointState;

// 材料基类：各向同性线弹性、塑性、超弹性等从此派生
class Material {
public:
    explicit Material(std::string name) : name_(std::move(name)) {}
    virtual ~Material() = default;

    const std::string& name() const { return name_; }

    double density() const { return density_; }
    void setDensity(double rho) { density_ = rho; }

    virtual std::string kind() const = 0;

    // 该材料每个积分点需要的标量历史变量个数（线弹性为 0）。
    // 单元据此一次性分配 history 数组，不再逐积分点堆分配状态对象。
    virtual int historySize() const { return 0; }

    // 本构接口：小应变线弹性只需 stress = D : strain
    // 返回 3 分量应力 {s11, s22, s12}（平面应力 Voigt 形式）
    virtual std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                                MaterialPointState& state) const = 0;

private:
    std::string name_;
    double density_ = 0.0;
};

} // namespace DGFEM
