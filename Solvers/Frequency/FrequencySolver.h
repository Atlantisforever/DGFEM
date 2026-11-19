#pragma once
#include "../../Core/Solver.h"
namespace DGFEM {
class FrequencySolver final : public Solver {
public:
    std::string name() const override { return "FrequencySolver"; }
    void solve(FemModle& model, Step& step) override;
};
}


