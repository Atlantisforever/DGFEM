#include "BuckleSolver.h"

#include "../../Core/Step.h"

#include <iostream>

namespace DGFEM {

void BuckleSolver::solve(FemModle&, Step& step) {
    std::cout << "[BuckleSolver] buckling analysis '"
              << step.name()
              << "' recognized; eigenvalue kernel unavailable\n";
}

} // namespace DGFEM


