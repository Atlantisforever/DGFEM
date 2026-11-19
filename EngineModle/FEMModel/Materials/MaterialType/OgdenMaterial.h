#pragma once
#include "HyperelasticMaterial.h"
namespace DGFEM {
class OgdenMaterial : public HyperelasticMaterial {
public:
    OgdenMaterial(std::string name);
    std::string kind() const override { return "HYPERELASTIC (OGDEN)"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


