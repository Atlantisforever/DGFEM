#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class SteadyStateDynamicsSolver final : public Solver {
public:
    std::string name() const override { return "SteadyStateDynamicsSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


