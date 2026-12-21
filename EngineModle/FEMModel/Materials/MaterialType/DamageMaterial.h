#pragma once
#include "Material.h"
namespace DGFEM {
class DamageMaterial : public Material {
public:
    DamageMaterial(std::string name);
    std::string kind() const override { return "DAMAGE"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


