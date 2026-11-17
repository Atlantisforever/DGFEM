#include "S4R.h"

#include "../../../../../Core/Material.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace DGFEM {

S4R::S4R(int id, const std::vector<int>& nodeIds, std::string type, bool reduced)
    : ShellElement(id, std::move(type), nodeIds),
      reduced_(reduced), numGauss_(reduced ? kNumGaussReduced : kNumGaussFull) {
    if (nodeIds.size() != static_cast<size_t>(kNumNodes))
        throw std::invalid_argument("S4R requires exactly 4 nodes");
}

std::array<double, S4R::kNumNodes> S4R::shape(double xi, double eta) {
    return {{
        0.25 * (1.0 - xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 + eta),
        0.25 * (1.0 - xi) * (1.0 + eta)
    }};
}

double S4R::hourglassStiffness(double youngModulus, double thickness) const {
    // 四节点壳沙漏模式刚度量级 k ~ E * t / 8
    return 0.125 * youngModulus * thickness;
}

double S4R::characteristicLength(const double* coords) const {
    return std::sqrt(std::abs(surfaceArea(coords)));
}

void S4R::lumpedMass(double density, double thickness,
                     const double* coords, double* out) const {
    const double m = density * thickness * std::abs(surfaceArea(coords)) / kNumNodes;
    for (int a = 0; a < kNumNodes; ++a) out[a] = m;
}

void S4R::initializeIntegrationPoints(const Material& mat) {
    const int nh = mat.historySize();
    const size_t ng = static_cast<size_t>(numGauss_);
    for (auto& field : strain_) field.assign(ng, 0.0);
    for (auto& field : stress_) field.assign(ng, 0.0);
    history_.assign(ng * static_cast<size_t>(nh), 0.0);
    states_.assign(ng, MaterialPointState{});

    std::vector<MaterialPointState*> ptrs;
    ptrs.reserve(ng);
    for (size_t g = 0; g < ng; ++g) {
        double* sc[MaterialPointState::kNumStrainComps];
        double* st[MaterialPointState::kNumStressComps];
        for (int c = 0; c < MaterialPointState::kNumStrainComps; ++c)
            sc[c] = &strain_[static_cast<size_t>(c)][g];
        for (int c = 0; c < MaterialPointState::kNumStressComps; ++c)
            st[c] = &stress_[static_cast<size_t>(c)][g];
        double* h = nh > 0 ? &history_[g * static_cast<size_t>(nh)] : nullptr;

        MaterialPointState& s = states_[g];
        s.bind(sc, st, h, nh);
        s.setMaterial(&mat);
        s.setOwner(this, static_cast<int>(g));
        ptrs.push_back(&s);
    }
    setIntegrationPoints(std::move(ptrs));
}

} // namespace DGFEM
