#include "ExplicitSolver.h"
#include "../../EngineModle/FEMModel/FemModle.h"
#include <iostream>

namespace DGFEM {

std::string ExplicitSolver::name() const {
    return "ExplicitSolver";
}

void ExplicitSolver::solve(FemModle& model) {
    // 阶段三实现中心差分交错时间层推进
    std::cout << "[ExplicitSolver] stub: central-difference time integration "
                 "will be implemented in stage 3. ("
              << model.numNodes() << " nodes, "
              << model.elements().size() << " elements)\n";
}

} // namespace DGFEM
