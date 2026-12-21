#pragma once
#include "Material.h"
namespace DGFEM {
class UserMaterial : public Material {
public:
    UserMaterial(std::string name);
    std::string kind() const override { return "USER MATERIAL"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
};
}


