#include "SysWeldSolver.h"
#include "EngineModle/FEMModel/FemModle.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace DGFEM {
namespace {
double generatedHeat(const FemModle& model) {
    double total = 0.;
    if (model.contact().active())
        for (const auto* pair : model.contact().select(""))
            total += pair->heatWork();
    return total;
}
}

void SysWeldSolver::weldEnergy(const std::vector<Element*>& solids,
        const std::vector<HeatTerms>& fields, const Step& step, std::vector<double>& energy) const {
    const auto& src = step.heat().weldSource.value();
    const auto& clock = *step.timeControl();
    const double u = (clock.currentTime() - .5*clock.usedDt()) / clock.totalTime();
    std::array<double,3> center{};
    for (int j=0; j<3; ++j) center[j] = (1.-u)*src.start[j] + u*src.end[j];

    // Lump the current volume to the corners of each deformable solid.
    std::fill(energy.begin(),energy.end(),0.);
    double total = 0.;
    for (std::size_t e=0; e<solids.size(); ++e) {
        const auto& elem = *solids[e];
        const double volume = fields[e].volume / elem.numNodes();
        for (int i=0; i<elem.numNodes(); ++i) {
            const auto* node = elem.node(i);
            const auto x = node->currentCoords();
            double r2 = 0.;
            for (int j=0; j<3; ++j) {
                const double r = (x[j]-center[j])/src.sigma;
                r2 += r*r;
            }
            if (r2>9.) continue;
            const double w = volume * std::exp(-.5*r2);
            energy.at(node->solveDof(Node::kDofTemperature)) += w;
            total += w;
        }
    }
    if (!(total>0.) || !std::isfinite(total))
        throw std::runtime_error("SysWeldSolver: no workpiece volume within 3 sigma; check path and mesh");
    const double absorbed = src.power * clock.usedDt();
    for (double& w : energy) w = (w/total)*absorbed;
}

void SysWeldSolver::observeState(const FemModle& model, double analysisTime) {
    // Capture the baseline after contact initialization, including on later steps.
    const bool first = !std::isfinite(report_.peakTemperature);
    if (first) initialHeat_ = generatedHeat(model);
    for (const Node* node : model.nodes()) {
        if (!node->meshActive() || node->rigid() || node->solveDof(Node::kDofTemperature) <= 0)
            continue;
        const double temperature = node->temp();
        if (!std::isfinite(temperature))
            throw std::runtime_error("SysWeldSolver: non-finite workpiece temperature");
        if (temperature > report_.peakTemperature) {
            report_.peakTemperature = temperature;
            report_.peakTime = analysisTime;
            report_.peakNode = node->getId();
            report_.peakPosition = node->currentCoords();
        }
    }
    if (!std::isfinite(report_.peakTemperature))
        throw std::runtime_error("SysWeldSolver requires a deformable thermal workpiece");
}

void SysWeldSolver::solve(FemModle& model, Step& step) {
    report_ = {};
    CoupledTemperatureDisplacementSolver::solve(model, step);
    report_.frictionHeat = generatedHeat(model) - initialHeat_;
    const auto& x = report_.peakPosition;
    std::ostringstream line;
    line << std::setprecision(16) << "[SysWeldSolver] " << step.name()
         << " peakT=" << report_.peakTemperature << " peakTime=" << report_.peakTime
         << " modelNode=" << report_.peakNode << " xyz=" << x[0] << ',' << x[1] << ',' << x[2]
         << " stepFrictionHeat=" << report_.frictionHeat;
    if (step.heat().weldSource)
        line << " sourceEnergy=" << step.heat().weldSource->power * step.timeControl()->currentTime();
    line << '\n';
    std::cout << line.str();
}
} // namespace DGFEM
