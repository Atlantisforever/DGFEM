#include "ElasticMaterial.h"
#include "../IntegrationPointState/ElasticMaterialPointState.h"
#include "MaterialPointState.h"

#include <memory>

namespace DGFEM {

ElasticMaterial::ElasticMaterial(std::string name, double young, double poisson)
    : Material(std::move(name)) {
    setElastic(young, poisson);
}

std::array<std::array<double, 3>, 3> ElasticMaterial::planeStressMatrix() const {
    const double E = young();
    const double nu = poisson();
    const double c = E / (1.0 - nu * nu);
    return {{
        {{ c,        c * nu,  0.0                }},
        {{ c * nu,   c,       0.0                }},
        {{ 0.0,      0.0,     c * (1.0 - nu) * 0.5 }}
    }};
}

std::array<double, 3> ElasticMaterial::computeStress(const std::array<double, 3>& strain,
                                                     MaterialPointState& state) const {
    const auto D = planeStressMatrix();
    std::array<double, 3> stress{0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            stress[i] += D[i][j] * strain[j];

    // 直接写入积分点状态（应变/应力分量）
    state.setStrain(strain.data());
    state.setStress(stress.data());
    return stress;
}

std::unique_ptr<MaterialPointState> ElasticMaterial::createPointState() const {
    return std::make_unique<ElasticMaterialPointState>();
}

} // namespace DGFEM


