#pragma once

// 求解器模块聚合头：按继承关系分为
//   Solver         顶层基类（位于 Core/Solver.h）
//   ExplicitSolver 显式求解器（*DYNAMIC, EXPLICIT）
//   StaticSolver   隐式静力求解器（*STATIC）
//   SolverFactory  由 Step 类型创建求解器
#include "../Core/Solver.h"
#include "ExplicitDynamics/ExplicitSolver.h"
#include "Static/StaticSolver.h"
#include "Generic/GenericSolver.h"
#include "Buckle/BuckleSolver.h"
#include "SolverFactory.h"
#include "SysWeld/SysWeldSolver.h"


