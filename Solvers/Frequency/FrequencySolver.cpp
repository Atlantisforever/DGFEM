#include "FrequencySolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void FrequencySolver::solve(FemModle&, Step& step) {
    std::cout << "[FrequencySolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


