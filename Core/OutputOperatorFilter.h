#pragma once

#include "OutputFilter.h"

namespace DGFEM {

class OutputOperatorFilter final : public OutputFilter {
public:
    OutputOperatorFilter(std::string name, std::string operation,
                         double limit, std::string invariant)
        : OutputFilter(std::move(name), "OPERATOR"),
          operation_(std::move(operation)), limit_(limit),
          invariant_(std::move(invariant)) {}

    std::string summary() const override;

private:
    std::string operation_;
    double limit_ = 0.0;
    std::string invariant_;
};

} // namespace DGFEM
