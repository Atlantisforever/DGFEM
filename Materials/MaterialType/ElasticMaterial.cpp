#include "ElasticMaterial.h"
#include "../IntegrationPointState/MaterialPointState.h"

namespace DGFEM {

ElasticMaterial::ElasticMaterial(std::string name, double young, double poisson)
    : Material(std::move(name)), E_(young), nu_(poisson) {}

std::array<std::array<double, 3>, 3> ElasticMaterial::planeStressMatrix() const {
    const double c = E_ / (1.0 - nu_ * nu_);
    return {{
        {{ c,        c * nu_, 0.0               }},
        {{ c * nu_,  c,       0.0               }},
        {{ 0.0,      0.0,     c * (1.0 - nu_) * 0.5 }}
    }};
}

std::array<double, 3> ElasticMaterial::computeStress(const std::array<double, 3>& strain,
                                                     MaterialPointState& state) const {
    const auto D = planeStressMatrix();
    std::array<double, 3> stress{0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            stress[i] += D[i][j] * strain[j];

    // 直接写入积分点视图指向的 SoA 数组
    state.setStrain(strain.data());
    state.setStress(stress.data());
    return stress;
}

} // namespace DGFEM
