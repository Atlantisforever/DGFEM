#pragma once
#include <array>
#include <vector>

namespace DGFEM {
class Element;
class Node;
class FemModle;
class Step;
class VariableMassScaling;

// 仅管理机械惯性。没有缩放定义时不缓存网格，也不额外装配质量。
class MassScaleManager {
public:
    void reset(FemModle& model);
    void beginStep(FemModle& model, const Step& step);
    void update(FemModle& model, const Step& step);
    bool active() const { return enabled_; }
    double massChange() const;
    double addedMass() const { return added_; }
    double massWork() const { return work_; }
    double initialKE() const { return initKE_; }
    double usedScale(const Element& elem) const;
    double usedDt(const Element& elem) const;
    int updates() const { return updates_; }
    const std::array<double,3>& momentum() const { return impulse_; }
    void limits(double mech, double contact);
    void thermal(double dt) { heatDt_ = dt; }
    double mechDt() const { return mechDt_; }
    double contactDt() const { return contDt_; }
    double heatDt() const { return heatDt_; }
private:
    struct Group {
        const VariableMassScaling* rule; // 对应原 Step 的关键字
        std::vector<Element*> cells;     // 仅本次有限滑移热力分析中的活动可变形单元
        double target = 0.;              // 本步目标增量，独立于实际积分步长
        int mark = 0;                    // 已经过的时间区间数
    };
    std::vector<Group> groups_;
    std::vector<double> physical_; // 模型节点顺序，原始平动质量
    // 以单元整体编号索引，区分本次推进使用的倍率和增量末重算值。
    std::vector<std::array<double,2>> before_;
    bool enabled_ = false;
    int updates_ = 0;
    double total_ = 0., added_ = 0.; // 模型原始总质量与当前附加质量
    double initKE_ = 0.;             // 步一零时刻的初始动能增量
    double work_ = 0.;               // 分析开始后重算质量引入的动能变化
    std::array<double,3> impulse_{}; // 更新质量时引入的动量变化
    double mechDt_ = 0., contDt_ = 0., heatDt_ = 0.;
    static double speed(const Group& group);
    void capture(const FemModle& model);
    static bool due(Group& group, const Step& step);
    void assemble(FemModle& model, const Step& step, bool initial);
};
} // namespace DGFEM
