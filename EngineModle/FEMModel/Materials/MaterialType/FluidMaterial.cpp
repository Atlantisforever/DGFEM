#include "FluidMaterial.h"

#include "../IntegrationPointState/FluidMaterialPointState.h"

#include <utility>

namespace DGFEM {

FluidMaterial::FluidMaterial(std::string name) : Material(std::move(name)) {}

std::array<double, 3> FluidMaterial::computeStress(
    const std::array<double, 3>& strain, MaterialPointState& state) const {
    state.setStrain(strain.data());
    return {0.0, 0.0, 0.0};
}

std::unique_ptr<MaterialPointState> FluidMaterial::createPointState() const {
    return std::make_unique<FluidMaterialPointState>();
}

void FluidMaterial::setEquationOfState(std::string type, std::vector<double> values) {
    eosType_ = std::move(type);
    eosValues_ = std::move(values);
}

void FluidMaterial::setViscosity(std::string definition, std::vector<double> values) {
    viscosityDefinition_ = std::move(definition);
    viscosityValues_ = std::move(values);
}

} // namespace DGFEM
