#pragma once
#include <utility>
#include <vector>

namespace DGFEM {
class InteractionObject;

// 接触对的界面参数。LINEAR 是单位面积的压力斜率，HARD 沿用单元估计的节点弹簧。
class ContactLaw {
public:
    void normal(const InteractionObject& src);
    void friction(const InteractionObject& src);
    void damping(const InteractionObject& src);
    void generation(double eta, double share);
    double eta() const { return eta_; }
    double share() const { return share_; }
    double slope() const { return slope_; }
    // 仅在仍有压入量时调用。LINEAR 卸载时阻尼可暂时超过弹力；
    // 几何分离后两者均为零。HARD 始终保持单侧约束。
    double normalLoad(double net) const {
        return slope_>0. || net>0. ? net : 0.;
    }
    double tangent() const { return tangent_; }
    // LINEAR 采用显式罚接触的默认临界阻尼比。保留原有 HARD 无阻尼对照。
    double damp() const { return dampSet_ ? damp_ : (slope_>0. ? .03 : 0.); }
    double fraction() const { return frac_; }
    bool hasTemp() const { return table_.size()>1; }
    bool hasFriction() const { return !table_.empty(); }
    double mu(double temp) const;
private:
    double slope_ = 0.;
    double tangent_ = 0.; // 指定切向牵引力斜率，未指定时用硬接触估计
    double damp_ = 0., frac_ = 1.; // 临界阻尼比与切向阻尼比例
    bool normalSet_ = false, dampSet_ = false;
    bool heatSet_ = false;
    double eta_ = 1., share_ = .5; // 耗散转热比例、接触对输入第一面的分配比例
    std::vector<std::pair<double,double>> table_; // 接触点平均温度、摩擦系数
};
} // namespace DGFEM
