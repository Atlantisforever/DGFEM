#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class SoilsSolver final : public Solver {
public:
    std::string name() const override { return "SoilsSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


