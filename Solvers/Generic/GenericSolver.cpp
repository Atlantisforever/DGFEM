#include "GenericSolver.h"
#include "../../Core/Step.h"

#include <iostream>

namespace DGFEM {

void GenericSolver::solve(FemModle&, Step& step) {
    std::cout << "[GenericSolver] analysis '"
              << step.analysisKeyword()
              << "' recognized; specialized kernel unavailable\n";
}

} // namespace DGFEM


