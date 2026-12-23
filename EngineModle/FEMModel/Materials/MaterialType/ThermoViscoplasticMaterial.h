#pragma once

#include "../../../Core/Material.h"

namespace DGFEM {

// 三维 J2 Johnson–Cook 热黏塑性；平面应力路径暂不支持。
class ThermoViscoplasticMaterial final : public Material {
public:
    using Material::Material;

    std::string kind() const override { return "THERMO-VISCOPLASTIC (JOHNSON COOK)"; }
    int historySize() const override;
    bool thermalSolid() const override { return true; }
    void initThermalPoint(double temp, MaterialPointState& point) const override;
    bool supportsSolidStress() const override { return heat().hardJC.has_value(); }

    std::array<double,3> computeStress(const std::array<double,3>&,
                                       MaterialPointState&) const override;
    void updateMatPointSolid(const MaterialPointKinematics& kin,
                             MaterialPointState& trial) const override;
    std::unique_ptr<MaterialPointState> createPointState() const override;

private:
    void tangent(double ep, double rate, double temp, double& flow,
                 double& hard, double& visc) const;
};

} // namespace DGFEM
