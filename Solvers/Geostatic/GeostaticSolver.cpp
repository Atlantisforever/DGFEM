#include "GeostaticSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void GeostaticSolver::solve(FemModle&, Step& step) {
    std::cout << "[GeostaticSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


