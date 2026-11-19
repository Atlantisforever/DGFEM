#include "ModulatedAmplitude.h"

#include <cmath>

namespace DGFEM {

void ModulatedAmplitude::setParameters(double a0, double amplitude, double t0,
                                       double omega0, double phase) {
    a0_     = a0;
    amp_    = amplitude;
    t0_     = t0;
    omega0_ = omega0;
    phase_  = phase;
}

double ModulatedAmplitude::value(double time) const {
    // s(t) = a0 + A·cos(ω0·(t − t0) + φ0)
    return a0_ + amp_ * std::cos(omega0_ * (time - t0_) + phase_);
}

} // namespace DGFEM


