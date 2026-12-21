#include "HeatTransferSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void HeatTransferSolver::solve(FemModle&, Step& step) {
    std::cout << "[HeatTransferSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


