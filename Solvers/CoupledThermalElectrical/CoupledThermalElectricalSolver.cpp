#include "CoupledThermalElectricalSolver.h"
#include "../../Core/Step.h"
#include <iostream>
namespace DGFEM {
void CoupledThermalElectricalSolver::solve(FemModle&, Step& step) {
    std::cout << "[CoupledThermalElectricalSolver] analysis '" << step.name() << "' recognized; numerical kernel unavailable\\n";
}
}


