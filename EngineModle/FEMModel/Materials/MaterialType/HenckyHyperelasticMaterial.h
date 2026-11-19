#pragma once
#include "HyperelasticMaterial.h"
namespace DGFEM {
class HenckyHyperelasticMaterial : public HyperelasticMaterial {
public:
    HenckyHyperelasticMaterial(std::string name);
    std::string kind() const override { return "HYPERELASTIC (HENCKY)"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


