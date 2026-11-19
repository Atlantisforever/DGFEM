#pragma once

#include "../../Core/Solver.h"

namespace DGFEM {

class GenericSolver final : public Solver {
public:
    std::string name() const override {
        return "GenericAnalysisSolver";
    }

    void solve(FemModle& model, Step& step) override;
};

} // namespace DGFEM


