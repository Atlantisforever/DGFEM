#include "ElectromagneticSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void ElectromagneticSolver::solve(FemModle&, Step& step) {
    std::cout << "[ElectromagneticSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


