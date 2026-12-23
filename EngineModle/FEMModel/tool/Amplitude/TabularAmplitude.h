#pragma once

#include "Amplitude.h"

#include <cstddef>
#include <utility>
#include <vector>

namespace DGFEM {

// DEFINITION=TABULAR（默认）：时间-幅值点对，段内线性插值，
// 早于首点取首值、晚于末点取末值（Abaqus 外推为常数的口径）。
class TabularAmplitude : public Amplitude {
public:
    explicit TabularAmplitude(std::string name) : Amplitude(std::move(name)) {}

    const char* definition() const override { return "TABULAR"; }

    void addPoint(double time, double amplitude) {
        points_.emplace_back(time, amplitude);
    }
    std::size_t numPoints() const { return points_.size(); }
    const std::vector<std::pair<double, double>>& points() const { return points_; }

protected:
    double value(double time) const override;
    std::optional<double> slope(double start, double end) const override;

private:
    std::vector<std::pair<double, double>> points_;   // (time, amplitude)
};

} // namespace DGFEM


