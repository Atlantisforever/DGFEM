#include "SoilsSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void SoilsSolver::solve(FemModle&, Step& step) {
    std::cout << "[SoilsSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


