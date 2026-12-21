#pragma once

#include "OutputFilter.h"

namespace DGFEM {

class ButterworthFilter final : public OutputFilter {
public:
    ButterworthFilter(std::string name, double cutoffFrequency, int order)
        : OutputFilter(std::move(name), "BUTTERWORTH"),
          cutoffFrequency_(cutoffFrequency), order_(order) {}

    double cutoffFrequency() const { return cutoffFrequency_; }
    int order() const { return order_; }
    std::string summary() const override;

private:
    double cutoffFrequency_ = 0.0;
    int order_ = 2;
};

} // namespace DGFEM
