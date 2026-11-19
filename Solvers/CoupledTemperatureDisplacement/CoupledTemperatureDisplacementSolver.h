#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class CoupledTemperatureDisplacementSolver final : public Solver {
public:
    std::string name() const override { return "CoupledTemperatureDisplacementSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


