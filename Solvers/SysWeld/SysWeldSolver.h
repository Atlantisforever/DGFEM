#pragma once

#include "../CoupledTemperatureDisplacement/CoupledTemperatureDisplacementSolver.h"
#include <array>
#include <limits>

namespace DGFEM {

struct WeldStepReport {
    double peakTemperature = -std::numeric_limits<double>::infinity();
    double peakTime = 0.;
    int peakNode = 0;  // model-wide ID
    std::array<double, 3> peakPosition{};
    double frictionHeat = 0.;  // generated on both sides during this step
};

// Explicit welding steps share the model's thermal, contact and material histories.
class SysWeldSolver final : public CoupledTemperatureDisplacementSolver {
public:
    std::string name() const override { return "SysWeldSolver"; }
    void solve(FemModle& model, Step& step) override;
    const WeldStepReport& report() const noexcept { return report_; }

private:
    void weldEnergy(const std::vector<Element*>& solids, const std::vector<HeatTerms>& fields,
                    const Step& step, std::vector<double>& energy) const override;
    void observeState(const FemModle& model, double analysisTime) override;
    WeldStepReport report_;
    double initialHeat_ = 0.;
};

} // namespace DGFEM
