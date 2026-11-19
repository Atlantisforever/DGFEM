#include "DecayAmplitude.h"

#include <cmath>

namespace DGFEM {

void DecayAmplitude::setParameters(double a0, double amplitude, double t0, double decayTime) {
    a0_  = a0;
    amp_ = amplitude;
    t0_  = t0;
    tau_ = decayTime;
}

double DecayAmplitude::value(double time) const {
    if (time < t0_) return a0_;
    // s = a0 + A·(1 − e^(−(t − t0)/τ))
    if (tau_ <= 0.0) return a0_ + amp_;
    return a0_ + amp_ * (1.0 - std::exp(-(time - t0_) / tau_));
}

} // namespace DGFEM


