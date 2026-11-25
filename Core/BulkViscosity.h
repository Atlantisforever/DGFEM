#pragma once

namespace DGFEM {

class BulkViscosity {
public:
    constexpr BulkViscosity() = default;
    constexpr BulkViscosity(double linear, double quadratic)
        : linear_(linear), quadratic_(quadratic) {}

    constexpr double linear() const { return linear_; }
    constexpr double quadratic() const { return quadratic_; }

private:
    // Abaqus/Explicit 未指定体积黏性数据行时采用的系数。
    double linear_ = 0.06;
    double quadratic_ = 1.2;
};

} // namespace DGFEM
