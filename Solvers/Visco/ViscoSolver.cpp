#include "ViscoSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void ViscoSolver::solve(FemModle&, Step& step) {
    std::cout << "[ViscoSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


