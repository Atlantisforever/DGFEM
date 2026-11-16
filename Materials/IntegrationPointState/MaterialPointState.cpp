#include "MaterialPointState.h"

#include <cmath>

namespace DGFEM {

void MaterialPointState::bind(double* const strainComps[kNumStrainComps],
                              double* const stressComps[kNumStressComps],
                              double* history, int numHistory) {
    for (int c = 0; c < kNumStrainComps; ++c) strain_[c] = strainComps[c];
    for (int c = 0; c < kNumStressComps; ++c) stress_[c] = stressComps[c];
    history_ = history;
    numHistory_ = numHistory;
}

void MaterialPointState::setStrain(const double* e3) {
    for (int c = 0; c < kNumStrainComps; ++c) strain_[c][0] = e3[c];
}

void MaterialPointState::strainTo(double* out3) const {
    for (int c = 0; c < kNumStrainComps; ++c) out3[c] = strain_[c][0];
}

void MaterialPointState::setStress(const double* s3) {
    for (int c = 0; c < kNumStressComps; ++c) stress_[c][0] = s3[c];
}

void MaterialPointState::stressTo(double* out3) const {
    for (int c = 0; c < kNumStressComps; ++c) out3[c] = stress_[c][0];
}

void MaterialPointState::clear() {
    for (int c = 0; c < kNumStrainComps; ++c) if (strain_[c]) strain_[c][0] = 0.0;
    for (int c = 0; c < kNumStressComps; ++c) if (stress_[c]) stress_[c][0] = 0.0;
    for (int i = 0; i < numHistory_; ++i) history_[i] = 0.0;
}

double MaterialPointState::vonMises() const {
    // 平面应力: sqrt(s11^2 - s11*s22 + s22^2 + 3*s12^2)
    if (!valid()) return 0.0;
    const double s11 = stress_[0][0], s22 = stress_[1][0], s12 = stress_[2][0];
    return std::sqrt(s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12);
}

} // namespace DGFEM
