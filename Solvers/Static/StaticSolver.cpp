#include "StaticSolver.h"
#include <iostream>

namespace DGFEM {

std::string StaticSolver::name() const {
    return "StaticSolver";
}

void StaticSolver::solve(FemModle& model) {
    // 阶段四实现 Newton 迭代
    std::cout << "[StaticSolver] implicit static solution "
                 "will be implemented in stage 4.\n";
}

} // namespace DGFEM
