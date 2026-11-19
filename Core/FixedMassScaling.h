#pragma once

#include "MassScaling.h"

namespace DGFEM {

class FixedMassScaling final : public MassScaling {
public:
    FixedMassScaling(std::string elset, std::string type,
                     double dt, double factor)
        : MassScaling(std::move(elset), std::move(type)),
          dt_(dt), factor_(factor) {}

    double dt() const { return dt_; }
    double factor() const { return factor_; }
    std::string summary() const override;

private:
    double dt_ = 0.0;
    double factor_ = 0.0;
};

} // namespace DGFEM
