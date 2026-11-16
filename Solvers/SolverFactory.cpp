#include "SolverFactory.h"

#include "Explicit/ExplicitSolver.h"
#include "Static/StaticSolver.h"

namespace DGFEM {

std::unique_ptr<Solver> createSolver(Step::Type type) {
    switch (type) {
        case Step::Type::ExplicitDynamic: return std::make_unique<ExplicitSolver>();
        case Step::Type::Static:          return std::make_unique<StaticSolver>();
        default:                          return nullptr;
    }
}

} // namespace DGFEM
