#include "MaterialPointState.h"

#include <cmath>

namespace DGFEM {

void MaterialPointState::setStrain(const double* e3) {
    for (int c = 0; c < kNumPlaneComps; ++c) strain_[static_cast<size_t>(c)] = e3[c];
}

void MaterialPointState::strainTo(double* out3) const {
    for (int c = 0; c < kNumPlaneComps; ++c) out3[c] = strain_[static_cast<size_t>(c)];
}

void MaterialPointState::setStress(const double* s3) {
    for (int c = 0; c < kNumPlaneComps; ++c) stress_[static_cast<size_t>(c)] = s3[c];
}

void MaterialPointState::stressTo(double* out3) const {
    for (int c = 0; c < kNumPlaneComps; ++c) out3[c] = stress_[static_cast<size_t>(c)];
}

void MaterialPointState::clear() {
    for (double& e : strain_) e = 0.0;
    for (double& s : stress_) s = 0.0;
    for (double& h : history_) h = 0.0;
}

double MaterialPointState::vonMises() const {
    // 平面应力: sqrt(s11^2 - s11*s22 + s22^2 + 3*s12^2)
    const double s11 = stress_[0], s22 = stress_[1], s12 = stress_[2];
    return std::sqrt(s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12);
}

} // namespace DGFEM


