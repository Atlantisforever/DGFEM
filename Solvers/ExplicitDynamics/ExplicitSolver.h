#pragma once

#include "../../Core/Solver.h"
#include <optional>
#include <vector>

namespace DGFEM {

struct ModelEnergy;

// Box 6.1 的时间推进与装配。单元负责其空间离散和材料更新。
class ExplicitSolver : public Solver {
public:
    // 最近一个已接受增量的诊断。
    struct IncrInfo {
        double stepTime;  // 接受状态在当前分析步内的时间
        double increment; // 实际走过的时间增量
    };

    std::string name() const override;
    void solve(FemModle& model, Step& step) override;
    const std::optional<IncrInfo>& lastIncrInfo() const noexcept {
        return lastIncrInfo_;
    }

protected:
    using Energy = ModelEnergy;
    // 位移和广义坐标的推进。有限转动可由具体运动学策略覆写。
    virtual void updateNodeDisp(const Step& step, const FemModle& model,
                                const std::vector<double>& halfVelocity, double dt,
                                std::vector<double>& displacement) const;
    // 通用于 Box 6.1 的两次半步速度更新。
    static void updateNodeVel(const FemModle& model, std::vector<double>& velocity,
                              const std::vector<double>& acceleration, double halfIncrement);
    virtual void checkIncrement(const Step&, double, const Energy&) const {}
    virtual void frameReady(const FemModle&, const Step&, const Energy&) {}

private:
    std::optional<IncrInfo> lastIncrInfo_;
};

} // namespace DGFEM


