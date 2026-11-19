#include "PlasticMaterial.h"

#include "../IntegrationPointState/PlasticMaterialPointState.h"

namespace DGFEM {

PlasticMaterial::PlasticMaterial(std::string name) : Material(std::move(name)) {}

std::array<double, 3> PlasticMaterial::computeStress(
    const std::array<double, 3>& strain, MaterialPointState& state) const {
    // Phase 3 only builds the material graph. Keep a deterministic elastic
    // placeholder so later solver work can replace this constitutive law.
    const double E = young();
    const std::array<double, 3> stress{E * strain[0], E * strain[1], E * strain[2]};
    state.setStrain(strain.data());
    state.setStress(stress.data());
    return stress;
}

std::unique_ptr<MaterialPointState> PlasticMaterial::createPointState() const {
    return std::make_unique<PlasticMaterialPointState>();
}

} // namespace DGFEM


