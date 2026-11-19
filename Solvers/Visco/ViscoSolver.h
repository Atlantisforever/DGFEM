#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class ViscoSolver final : public Solver {
public:
    std::string name() const override { return "ViscoSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


