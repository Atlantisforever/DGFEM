#pragma once

#include "../../Core/Solver.h"

namespace DGFEM {

class BuckleSolver final : public Solver {
public:
    std::string name() const override {
        return "BuckleSolver";
    }

    void solve(FemModle& model, Step& step) override;
};

} // namespace DGFEM


