#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class GeostaticSolver final : public Solver {
public:
    std::string name() const override { return "GeostaticSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


