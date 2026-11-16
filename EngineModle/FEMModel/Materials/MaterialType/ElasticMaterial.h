#pragma once

#include "../../../Core/Material.h"
#include <array>

namespace DGFEM {

// 小变形各向同性线弹性材料（*ELASTIC, TYPE=ISOTROPIC）
class ElasticMaterial : public Material {
public:
    ElasticMaterial(std::string name, double young, double poisson);

    std::string kind() const override { return "ELASTIC (ISOTROPIC)"; }

    double young() const { return E_; }
    double poisson() const { return nu_; }
    void setElastic(double young, double poisson) { E_ = young; nu_ = poisson; }

    // 平面应力本构矩阵 D (3x3, Voigt {11,22,12})
    std::array<std::array<double, 3>, 3> planeStressMatrix() const;

    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;

private:
    double E_ = 0.0;
    double nu_ = 0.0;
};

} // namespace DGFEM
