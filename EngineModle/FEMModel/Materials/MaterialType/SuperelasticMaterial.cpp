#include "SuperelasticMaterial.h"

#include <stdexcept>
#include <utility>

#include "../IntegrationPointState/SuperelasticMaterialPointState.h"

namespace DGFEM {

SuperelasticMaterial::SuperelasticMaterial(std::string name,
                                           SuperelasticParameters parameters)
    : Material(std::move(name)), parameters_(std::move(parameters)) {}

std::array<double, 3> SuperelasticMaterial::computeStress(
    const std::array<double, 3>& strain, MaterialPointState& state) const {
    (void)strain;
    (void)state;
    throw std::logic_error(
        "Abaqus *SUPERELASTIC parameters were read, but constitutive stress integration "
        "is not implemented");
}

std::unique_ptr<MaterialPointState> SuperelasticMaterial::createPointState() const {
    return std::make_unique<SuperelasticMaterialPointState>();
}

} // namespace DGFEM
