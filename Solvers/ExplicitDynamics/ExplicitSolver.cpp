#include "ExplicitSolver.h"
#include "../../EngineModle/FEMModel/FemModle.h"
#include <iostream>

namespace DGFEM {

std::string ExplicitSolver::name() const {
    return "ExplicitSolver";
}

void ExplicitSolver::solve(FemModle& model, Step& step) {
    // 阶段三实现中心差分交错时间层推进
    // 时间控制已与 Step 关联：时长来自 step.timePeriod()，推进经 TimeControl
    std::cout << "[ExplicitSolver] stub: central-difference time integration "
                 "will be implemented in stage (step '" << step.name() << "')\n";
}

} // namespace DGFEM


