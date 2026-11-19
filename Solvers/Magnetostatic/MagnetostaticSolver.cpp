#include "MagnetostaticSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void MagnetostaticSolver::solve(FemModle&, Step& step) {
    std::cout << "[MagnetostaticSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


