#pragma once
#include "Material.h"
namespace DGFEM {
class CreepMaterial : public Material {
public:
    CreepMaterial(std::string name);
    std::string kind() const override { return "CREEP"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


