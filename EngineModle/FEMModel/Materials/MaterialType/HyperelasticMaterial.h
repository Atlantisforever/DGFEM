#pragma once
#include "Material.h"
namespace DGFEM {
class HyperelasticMaterial : public Material {
public:
    HyperelasticMaterial(std::string name);
    std::string kind() const override { return "HYPERELASTIC"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


