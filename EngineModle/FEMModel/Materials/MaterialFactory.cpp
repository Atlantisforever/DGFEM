#include "MaterialFactory.h"

#include "MaterialType/ElasticMaterial.h"
#include "MaterialType/FluidMaterial.h"
#include "MaterialType/HenckyHyperelasticMaterial.h"
#include "MaterialType/HyperelasticMaterial.h"
#include "MaterialType/MooneyRivlinMaterial.h"
#include "MaterialType/NeoHookeanMaterial.h"
#include "MaterialType/OgdenMaterial.h"
#include "MaterialType/PlasticMaterial.h"
#include "MaterialType/SuperelasticMaterial.h"
#include "MaterialType/ThermoViscoplasticMaterial.h"

namespace DGFEM {

std::unique_ptr<Material> MaterialFactory::create(const MaterialDefinition& definition,
                                                  std::string& error) {
    if (definition.name.empty()) {
        error = "material has no name";
        return nullptr;
    }
    if (!definition.errors.empty()) {
        error = "invalid material definition";
        for (const auto& issue : definition.errors) error += "; " + issue;
        return nullptr;
    }

    const bool fluid = definition.hasEquationOfState || definition.hasViscosity;
    // 统计互斥的本构类型，用于检查材料定义冲突。
    const int nFamilies = static_cast<int>(fluid) +
        static_cast<int>(definition.hyperelastic.has_value()) +
        static_cast<int>(definition.plastic) +
        static_cast<int>(definition.superelastic.has_value());
    if (nFamilies > 1) {
        error = "conflicting fluid, hyperelastic, plastic, and superelastic material behaviors";
        return nullptr;
    }
    if (definition.plastic && !definition.elastic) {
        error = "*PLASTIC requires a supported *ELASTIC definition";
        return nullptr;
    }
    if (definition.heat.rateJC && !definition.heat.hardJC) {
        error = "*RATE DEPENDENT, TYPE=JOHNSON COOK requires *PLASTIC, HARDENING=JOHNSON COOK";
        return nullptr;
    }
    if (definition.superelastic && !definition.elastic) {
        error = "*SUPERELASTIC requires *ELASTIC to define the austenite response";
        return nullptr;
    }

    std::unique_ptr<Material> material;
    if (fluid) {
        auto fluidMat = std::make_unique<FluidMaterial>(definition.name);
        if (definition.hasEquationOfState)
            fluidMat->setEquationOfState(definition.equationOfStateType,
                                              definition.equationOfStateValues);
        if (definition.hasViscosity)
            fluidMat->setViscosity(definition.viscosityDefinition,
                                        definition.viscosityValues);
        material = std::move(fluidMat);
    } else if (definition.hyperelastic) {
        switch (*definition.hyperelastic) {
        case MaterialDefinition::HyperelasticModel::Hencky:
            material = std::make_unique<HenckyHyperelasticMaterial>(definition.name);
            break;
        case MaterialDefinition::HyperelasticModel::NeoHookean:
            material = std::make_unique<NeoHookeanMaterial>(definition.name);
            break;
        case MaterialDefinition::HyperelasticModel::MooneyRivlin:
            material = std::make_unique<MooneyRivlinMaterial>(definition.name);
            break;
        case MaterialDefinition::HyperelasticModel::Ogden:
            material = std::make_unique<OgdenMaterial>(definition.name);
            break;
        case MaterialDefinition::HyperelasticModel::Generic:
            material = std::make_unique<HyperelasticMaterial>(definition.name);
            break;
        }
    } else if (definition.heat.hardJC) {
        if (!definition.elastic) {
            error = "Johnson-Cook plasticity requires *ELASTIC";
            return nullptr;
        }
        material = std::make_unique<ThermoViscoplasticMaterial>(definition.name);
    } else if (definition.plastic) {
        material = std::make_unique<PlasticMaterial>(definition.name, definition.isotropicHardening);
    } else if (definition.superelastic) {
        material = std::make_unique<SuperelasticMaterial>(definition.name,
                                                          *definition.superelastic);
    } else if (definition.elastic) {
        material = std::make_unique<ElasticMaterial>(definition.name,
                                                     (*definition.elastic)[0],
                                                     (*definition.elastic)[1]);
    } else {
        error = "no supported constitutive behavior was defined";
        return nullptr;
    }

    material->setHeat(definition.heat);
    if (definition.density) material->setDensity(*definition.density);
    if (definition.elastic) {
        material->setElastic((*definition.elastic)[0], (*definition.elastic)[1]);
    }
    material->setInputKeywords(definition.inputKeywords);
    return material;
}

} // namespace DGFEM
