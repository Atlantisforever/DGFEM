#include "TabularAmplitude.h"

namespace DGFEM {

std::optional<double> TabularAmplitude::slope(double start, double end) const {
    const auto count = points_.size();
    // 步初装配需要分段线性幅值的右导数，尤其是从停留切换到行进的拐点。
    if (start==end && count>=2) {
        if (start<points_.front().first) return 0.;
        for (std::size_t i=1; i<count; ++i) {
            const auto& a = points_[i-1];
            const auto& b = points_[i];
            if (start<b.first) return (b.second-a.second)/(b.first-a.first);
        }
        return 0.;
    }
    if (count<2 || end<=points_.front().first || start>=points_.back().first) return 0.;
    for (std::size_t i=1; i<count; ++i) {
        const auto& a = points_[i-1];
        const auto& b = points_[i];
        if (end>b.first) continue;
        if (start<a.first || b.first<=a.first) return std::nullopt;
        return (b.second-a.second)/(b.first-a.first);
    }
    return std::nullopt;
}

double TabularAmplitude::value(double time) const {
    const std::size_t n = points_.size();
    if (n == 0) return 0.0;
    if (n == 1 || time <= points_.front().first) return points_.front().second;
    if (time >= points_.back().first) return points_.back().second;

    for (std::size_t i = 1; i < n; ++i) {
        const double t1 = points_[i].first;
        if (time <= t1) {
            const double t0 = points_[i - 1].first;
            const double a0 = points_[i - 1].second;
            const double a1 = points_[i].second;
            const double dt = t1 - t0;
            if (dt <= 0.0) return a1;
            const double s = (time - t0) / dt;
            return a0 + s * (a1 - a0);
        }
    }
    return points_.back().second;
}

} // namespace DGFEM


