#include "SmoothStepAmplitude.h"

#include <stdexcept>
#include <utility>

namespace DGFEM {

SmoothStepAmplitude::SmoothStepAmplitude(std::string name, double smooth)
    : Amplitude(std::move(name)) {
    setSmooth(smooth);
}

void SmoothStepAmplitude::setSmooth(double s) {
    if (s < 0.0 || s > 0.5)
        throw std::invalid_argument("SmoothStepAmplitude: SMOOTH must be in [0, 0.5]");
    smooth_ = s;
}

void SmoothStepAmplitude::addRow(const std::vector<double>& row) {
    if (row.size() % 2 != 0)
        throw std::invalid_argument("SmoothStepAmplitude: data row needs (time, amplitude) pairs");
    data_.insert(data_.end(), row.begin(), row.end());
}

void SmoothStepAmplitude::setData(std::vector<double> values) {
    if (values.size() % 2 != 0)
        throw std::invalid_argument("SmoothStepAmplitude: data needs (time, amplitude) pairs");
    data_ = std::move(values);
}

std::vector<std::pair<double, double>> SmoothStepAmplitude::points() const {
    std::vector<std::pair<double, double>> out;
    out.reserve(numPoints());
    for (std::size_t i = 0; i + 1 < data_.size(); i += 2)
        out.emplace_back(data_[i], data_[i + 1]);
    return out;
}

double SmoothStepAmplitude::value(double time) const {
    const std::size_t n = numPoints();
    if (n == 0) return 0.0;

    const double firstT = data_[0];
    const double firstA = data_[1];
    if (n == 1 || time <= firstT) return firstA;

    const double lastT = data_[data_.size() - 2];
    const double lastA = data_[data_.size() - 1];
    if (time >= lastT) return lastA;

    for (std::size_t i = 1; i < n; ++i) {
        const double t1 = data_[2 * i];
        if (time <= t1) {
            const double t0 = data_[2 * (i - 1)];
            const double a0 = data_[2 * (i - 1) + 1];
            const double a1 = data_[2 * i + 1];
            const double dt = t1 - t0;
            if (dt <= 0.0) return a1;

            const double xi = (time - t0) / dt;
            // Abaqus SMOOTH STEP: ξ^3 (10 - 15ξ + 6ξ^2)
            const double w = xi * xi * xi * (10.0 - 15.0 * xi + 6.0 * xi * xi);
            return a0 + w * (a1 - a0);
        }
    }
    return lastA;
}

} // namespace DGFEM


