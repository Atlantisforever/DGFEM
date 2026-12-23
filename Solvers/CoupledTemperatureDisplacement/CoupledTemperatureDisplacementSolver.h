#pragma once
#include "../../Core/Solver.h"
#include <vector>
namespace DGFEM {
class Element;
struct HeatTerms;
class CoupledTemperatureDisplacementSolver : public Solver {
public:
    std::string name() const override { return "CoupledTemperatureDisplacementSolver"; }
    void solve(FemModle& model, Step& step) override;
protected:
    virtual void weldEnergy(const std::vector<Element*>& solids, const std::vector<HeatTerms>& fields,
                            const Step& step, std::vector<double>& energy) const;
    // Called at the initialized step boundary and after each accepted increment.
    virtual void observeState(const FemModle&, double /* analysisTime */) {}
};
}


