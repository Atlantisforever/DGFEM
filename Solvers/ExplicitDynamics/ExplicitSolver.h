#pragma once

#include "../../Core/Solver.h"

namespace DGFEM {

// 显式求解器：*DYNAMIC, EXPLICIT -> ExplicitSolver
// 阶段三实现中心差分交错时间层推进；当前为接口占位
class ExplicitSolver : public Solver {
public:
    std::string name() const override;
    void solve(FemModle& model, Step& step) override;
};

} // namespace DGFEM


