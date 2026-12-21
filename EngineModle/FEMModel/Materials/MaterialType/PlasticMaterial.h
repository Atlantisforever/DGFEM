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
    bool supportsPlaneStress() const override { return !hardening_.empty(); }
    double shellHgRatio(const MaterialPointState& state) const override;
    int shellSubsteps(const MaterialPointKinematics& kin, const MaterialPointState& state) const override;
    bool supportsSolidStress() const override { return !hardening_.empty(); }
    void mapShell(MaterialPointState& point, double angle) const override;
    void updateMatPointSolid(const MaterialPointKinematics& kin, MaterialPointState& trial) const override;
    std::array<double, 3> updateMatPointShell(const MaterialPointKinematics& kin,
                                              MaterialPointState& state) const override;
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
    double thicknessLogStrain(const std::array<double, 3>& stress,
                             const MaterialPointState& state) const override;
    std::unique_ptr<MaterialPointState> createPointState() const override;

private:
    std::array<double, 3> returnPlanePoint(const std::array<double, 3>& trial,
                                           MaterialPointState& state) const;
    double yieldStress(double equivalentPlasticStrain) const;
    std::vector<std::array<double, 2>> hardening_;
};

} // namespace DGFEM


