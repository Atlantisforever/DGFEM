#pragma once
#include "HyperelasticMaterial.h"
namespace DGFEM {
class MooneyRivlinMaterial : public HyperelasticMaterial {
public:
    MooneyRivlinMaterial(std::string name);
    std::string kind() const override { return "HYPERELASTIC (MOONEY RIVLIN)"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


