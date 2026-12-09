#pragma once

#include "../../../Core/Material.h"

namespace DGFEM {

// Rate-independent J2 plasticity with tabular isotropic hardening in plane stress.
class PlasticMaterial : public Material {
public:
    explicit PlasticMaterial(std::string name, std::vector<std::array<double, 2>> hardening = {});

    std::string kind() const override { return "PLASTIC"; }
    // Equivalent plastic strain, in-plane plastic normal/engineering shear strains, and e33p.
    int historySize() const override { return 5; }
    bool supportsPlaneStress() const { return !hardening_.empty(); }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
    std::unique_ptr<MaterialPointState> createPointState() const override;

private:
    double yieldStress(double equivalentPlasticStrain) const;
    std::vector<std::array<double, 2>> hardening_;
};

} // namespace DGFEM


