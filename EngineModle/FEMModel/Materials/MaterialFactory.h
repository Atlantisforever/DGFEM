#pragma once

#include "../../../Core/Material.h"
#include "MaterialType/SuperelasticMaterial.h"

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// Abaqus *MATERIAL block accumulated before constructing a concrete Material.
// The *MATERIAL keyword supplies the name; material behavior is selected by
// its following property keywords.
struct MaterialDefinition {
    enum class HyperelasticModel { Generic, Hencky, NeoHookean, MooneyRivlin, Ogden };

    std::string name;
    HeatProps heat;
    std::optional<double> density;
    std::optional<std::array<double, 2>> elastic; // Young's modulus and Poisson ratio
    bool plastic = false;
    std::vector<std::array<double, 2>> isotropicHardening; // yield stress, equivalent plastic strain
    std::optional<HyperelasticModel> hyperelastic;
    std::optional<SuperelasticParameters> superelastic;

    bool hasEquationOfState = false;
    std::string equationOfStateType = "IDEAL GAS";
    std::vector<double> equationOfStateValues;

    bool hasViscosity = false;
    std::string viscosityDefinition = "NEWTONIAN";
    std::vector<double> viscosityValues;

    std::vector<MaterialKeywordData> inputKeywords;
    std::vector<std::string> errors;
    std::vector<std::string> warnings;
};

// Creates the concrete material after all property keywords for a *MATERIAL
// block have been collected.
class MaterialFactory {
public:
    static std::unique_ptr<Material> create(const MaterialDefinition& definition,
                                            std::string& error);
};

} // namespace DGFEM
