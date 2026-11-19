#pragma once

namespace DGFEM {

class BulkViscosity {
public:
    BulkViscosity(double linear, double quadratic)
        : linear_(linear), quadratic_(quadratic) {}

    double linear() const { return linear_; }
    double quadratic() const { return quadratic_; }

private:
    double linear_ = 0.06;
    double quadratic_ = 1.2;
};

} // namespace DGFEM
