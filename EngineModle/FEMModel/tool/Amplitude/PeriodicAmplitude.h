#pragma once

#include "Amplitude.h"

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// DEFINITION=PERIODIC：周期 T 内给 (time, amplitude) 点对，
// 任意时刻 t 先归约到 [0, T) 再查表（段内线性插值）。
class PeriodicAmplitude : public Amplitude {
public:
    PeriodicAmplitude(std::string name, double period)
        : Amplitude(std::move(name)), period_(period) {}

    const char* definition() const override { return "PERIODIC"; }

    double period() const { return period_; }
    void setPeriod(double p) { period_ = p; }
    void addPoint(double time, double amplitude) {
        points_.emplace_back(time, amplitude);
    }
    std::size_t numPoints() const { return points_.size(); }
    const std::vector<std::pair<double, double>>& points() const { return points_; }

protected:
    double value(double time) const override;

private:
    double period_ = 0.0;
    std::vector<std::pair<double, double>> points_;
};

} // namespace DGFEM
