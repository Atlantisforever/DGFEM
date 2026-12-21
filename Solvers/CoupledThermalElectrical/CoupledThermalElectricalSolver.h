#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class CoupledThermalElectricalSolver final : public Solver {
public:
    std::string name() const override { return "CoupledThermalElectricalSolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


