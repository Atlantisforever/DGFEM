#include "SteadyStateDynamicsSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void SteadyStateDynamicsSolver::solve(FemModle&, Step& step) {
    std::cout << "[SteadyStateDynamicsSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


