#include "StaticSolver.h"
#include "../../Core/Step.h"
#include <iostream>

namespace DGFEM {

std::string StaticSolver::name() const {
    return "StaticSolver";
}

void StaticSolver::solve(FemModle& model, Step& step) {
    // 阶段四实现 Newton 迭代
    std::cout << "[StaticSolver] implicit static solution "
                 "will be implemented in stage 4 (step '" << step.name() << "').\n";
}

} // namespace DGFEM


