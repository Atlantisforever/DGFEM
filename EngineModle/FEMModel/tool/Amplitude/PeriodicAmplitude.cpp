#include "PeriodicAmplitude.h"

namespace DGFEM {

double PeriodicAmplitude::value(double time) const {
    const std::size_t n = points_.size();
    if (n == 0 || period_ <= 0.0) return 0.0;

    // 归约到 [0, T)
    double t = time - period_ * static_cast<double>(static_cast<long long>(time / period_));
    if (t < 0.0) t += period_;

    if (t <= points_.front().first) return points_.front().second;
    if (t >= points_.back().first) return points_.back().second;

    for (std::size_t i = 1; i < n; ++i) {
        const double t1 = points_[i].first;
        if (t <= t1) {
            const double t0 = points_[i - 1].first;
            const double a0 = points_[i - 1].second;
            const double a1 = points_[i].second;
            const double dt = t1 - t0;
            if (dt <= 0.0) return a1;
            const double s = (t - t0) / dt;
            return a0 + s * (a1 - a0);
        }
    }
    return points_.back().second;
}

} // namespace DGFEM
