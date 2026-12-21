#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class MagnetostaticSolver final : public Solver {
public:
    std::string name() const override { return "MagnetostaticSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


