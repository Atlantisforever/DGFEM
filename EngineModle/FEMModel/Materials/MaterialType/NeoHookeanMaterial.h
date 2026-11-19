#pragma once
#include "HyperelasticMaterial.h"
namespace DGFEM {
class NeoHookeanMaterial : public HyperelasticMaterial {
public:
    NeoHookeanMaterial(std::string name);
    std::string kind() const override { return "HYPERELASTIC (NEO HOOKE)"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


