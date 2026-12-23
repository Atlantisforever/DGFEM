#pragma once
#include "MassScaling.h"

namespace DGFEM {
// 输入定义由模型持有。各 Step 只引用定义，调度计数和目标增量由运行时管理器保存。
class VariableMassScaling : public MassScaling {
public:
    VariableMassScaling(std::string set, std::string mode, int freq, int parts, double dt)
        : MassScaling(std::move(set),std::move(mode)), freq_(freq), parts_(parts), dt_(dt) {}
    const VariableMassScaling* variable() const override { return this; }
    int frequency() const { return freq_; }
    int intervals() const { return parts_; }
    virtual double targetDt(double) const { return dt_; }
    std::string summary() const override;
private:
    int freq_, parts_; // 以增量数或步时间区间数调度，二者互斥
    double dt_;        // BELOW MIN 的目标稳定增量
};

class RollingMassScaling final : public VariableMassScaling {
public:
    RollingMassScaling(std::string set, int freq, int parts, double feed, double len, int count)
        : VariableMassScaling(std::move(set),"ROLLING",freq,parts,0.),
          feed_(feed), length_(len), count_(count) {}
    double targetDt(double speed) const override;
    std::string summary() const override;
private:
    double feed_;    // 预计稳态进给速度
    double length_;  // 沿进给方向的平均单元长度
    int count_;      // 横截面节点数
};
} // namespace DGFEM
