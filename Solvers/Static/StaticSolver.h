#pragma once

#include "../../Core/Solver.h"

namespace DGFEM {

// 隐式求解器：*STATIC -> StaticSolver（阶段四实现 Newton 迭代）
class StaticSolver : public Solver {
public:
    std::string name() const override;
    void solve(FemModle& model, Step& step) override;
};

} // namespace DGFEM


