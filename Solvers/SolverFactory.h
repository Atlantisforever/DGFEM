#pragma once

#include "../Core/Step.h"
#include "../Core/Solver.h"
#include <memory>

namespace DGFEM {

// 由分析步类型选择求解器（*STEP 关键字 -> Solver 派生类）
std::unique_ptr<Solver> createSolver(Step::Type type);
void bindSysWeldSolvers(FemModle& model);

} // namespace DGFEM


