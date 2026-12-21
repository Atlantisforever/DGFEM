#pragma once
#include "Material.h"
namespace DGFEM {
class ViscoelasticMaterial : public Material {
public:
    ViscoelasticMaterial(std::string name);
    std::string kind() const override { return "VISCOELASTIC"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


