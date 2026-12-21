#include "PeriodicAmplitude.h"

#include <cmath>

namespace DGFEM {

void PeriodicAmplitude::setFourier(int nTerms, double omega0, double t0, double a0) {
    nTerms_ = nTerms;
    omega0_ = omega0;
    t0_     = t0;
    a0_     = a0;
}

void PeriodicAmplitude::addCosSinPair(double a, double b) {
    cosCoef_.push_back(a);
    sinCoef_.push_back(b);
}

double PeriodicAmplitude::value(double time) const {
    if (nTerms_ <= 0) return 0.0;

    // s(t) = a0 + Σ_{i=1..N} [ a_i·cos(i·ω0·(t−t0)) + b_i·sin(i·ω0·(t−t0)) ]
    double s = a0_;
    const double arg0 = omega0_ * (time - t0_);
    const std::size_t n = std::min<std::size_t>(static_cast<std::size_t>(nTerms_),
                                                std::min(cosCoef_.size(), sinCoef_.size()));
    for (std::size_t i = 0; i < n; ++i) {
        const double k = static_cast<double>(i + 1);
        s += cosCoef_[i] * std::cos(k * arg0) + sinCoef_[i] * std::sin(k * arg0);
    }
    return s;
}

} // namespace DGFEM


