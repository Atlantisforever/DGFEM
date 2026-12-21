#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class ElectromagneticSolver final : public Solver {
public:
    std::string name() const override { return "ElectromagneticSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


