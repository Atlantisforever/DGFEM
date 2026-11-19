#include "EquallySpacedAmplitude.h"

namespace DGFEM {

double EquallySpacedAmplitude::value(double time) const {
    const std::size_t n = values_.size();
    if (n == 0 || interval_ <= 0.0) return 0.0;

    const double x = (time - begin_) / interval_;
    if (x <= 0.0) return values_.front();
    if (x >= static_cast<double>(n - 1)) return values_.back();

    const std::size_t i = static_cast<std::size_t>(x);
    const double s = x - static_cast<double>(i);
    return values_[i] + s * (values_[i + 1] - values_[i]);
}

} // namespace DGFEM


