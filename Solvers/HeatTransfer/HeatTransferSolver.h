#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class HeatTransferSolver final : public Solver {
public:
    std::string name() const override { return "HeatTransferSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


