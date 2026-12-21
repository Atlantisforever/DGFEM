#include "CoupledTemperatureDisplacementSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void CoupledTemperatureDisplacementSolver::solve(FemModle&, Step& step) {
    std::cout << "[CoupledTemperatureDisplacementSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


