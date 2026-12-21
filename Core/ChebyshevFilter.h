#pragma once

#include "OutputFilter.h"

namespace DGFEM {

class ChebyshevFilter final : public OutputFilter {
public:
    ChebyshevFilter(std::string name, std::string type,
                    double cutoffFrequency, double ripple, int order)
        : OutputFilter(std::move(name), std::move(type)),
          cutoffFrequency_(cutoffFrequency), ripple_(ripple), order_(order) {}

    std::string summary() const override;

private:
    double cutoffFrequency_ = 0.0;
    double ripple_ = 0.0;
    int order_ = 2;
};

} // namespace DGFEM
