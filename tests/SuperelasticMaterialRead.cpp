#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/Materials/MaterialType/SuperelasticMaterial.h"
#include "Core/MaterialPointState.h"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace DGFEM;
namespace fs = std::filesystem;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void near(double actual, double expected, const char* message) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1.e-10)
        throw std::runtime_error(message);
}

class TemporaryDeck {
public:
    TemporaryDeck() {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        directory_ = fs::temp_directory_path() /
            ("DGFEM_SuperelasticRead_" + std::to_string(stamp));
        fs::create_directories(directory_);
        path_ = directory_ / "superelastic.inp";
    }

    ~TemporaryDeck() {
        std::error_code ignored;
        fs::remove_all(directory_, ignored);
    }

    const fs::path& path() const { return path_; }

private:
    fs::path directory_;
    fs::path path_;
};

void runSuperelasticMaterialReadTests();
void testSuperelasticMaterialBlock();

void testSuperelasticMaterialBlock();

void runSuperelasticMaterialReadTests() {
    try {
        testSuperelasticMaterialBlock();
    } catch (const std::exception& error) {
        std::cerr << "SuperelasticMaterialRead test failure: " << error.what() << '\n';
        throw;
    }
}

void testSuperelasticMaterialBlock() {
    TemporaryDeck deck;
    {
        std::ofstream out(deck.path());
        require(out.good(), "could not create superelastic material test deck");
        out << "*HEADING\n"
               "Superelastic material read regression\n"
               "*MATERIAL, NAME=Superelastic\n"
               "*SUPERELASTIC, NON ASSOCIATED=0.0426\n"
               "3.65481e+06, 0.33, 0.0426, 51953., 63498., 18057., 2574., 77929.\n"
               "0., 652.7, 652.7, 0.\n"
               "*DENSITY\n"
               "0.0006,\n"
               "*ELASTIC\n"
               "6.77732e+06, 0.33\n";
        require(out.good(), "could not write superelastic material test deck");
    }

    FemModle model("SuperelasticMaterialRead");
    require(model.loadFromInp(deck.path().string()),
            "superelastic material deck did not load");

    Material* material = model.findMaterial("Superelastic");
    const auto* superelastic = dynamic_cast<const SuperelasticMaterial*>(material);
    require(superelastic != nullptr,
            "*SUPERELASTIC did not construct a SuperelasticMaterial");
    require(superelastic->kind() == "SUPERELASTIC (PARAMETERS ONLY)",
            "superelastic material kind was not retained");

    near(superelastic->young(), 6.77732e6, "austenite Young's modulus was not read");
    near(superelastic->poisson(), 0.33, "austenite Poisson ratio was not read");
    near(superelastic->density(), 0.0006, "material density was not read");

    const auto& parameters = superelastic->parameters();
    near(parameters.martensiteYoung, 3.65481e6, "martensite Young's modulus was not read");
    near(parameters.martensitePoisson, 0.33, "martensite Poisson ratio was not read");
    near(parameters.uniaxialTransformationStrain, 0.0426,
         "uniaxial transformation strain was not read");
    near(parameters.tensileLoadingStartStress, 51953.,
         "tensile loading start stress was not read");
    near(parameters.tensileLoadingEndStress, 63498.,
         "tensile loading end stress was not read");
    near(parameters.tensileUnloadingStartStress, 18057.,
         "tensile unloading start stress was not read");
    near(parameters.tensileUnloadingEndStress, 2574.,
         "tensile unloading end stress was not read");
    near(parameters.compressionLoadingStartStress, 77929.,
         "compression loading start stress was not read");
    near(parameters.referenceTemperature, 0.0, "reference temperature was not read");
    near(parameters.loadingStressTemperatureSlope, 652.7,
         "loading stress-temperature slope was not read");
    near(parameters.unloadingStressTemperatureSlope, 652.7,
         "unloading stress-temperature slope was not read");
    require(parameters.volumetricTransformationStrain.has_value(),
            "NON ASSOCIATED value was not parsed");
    near(superelastic->volumetricTransformationStrain(), 0.0426,
         "volumetric transformation strain was not retained");
    require(!parameters.shapeSetFieldVariable.has_value() &&
            parameters.shapeSetFieldTriggerValue.has_value(),
            "fourth shape-setting data value was not retained without activating a field");
    near(*parameters.shapeSetFieldTriggerValue, 0.0,
         "shape-setting trigger value was not read");

    // Parsing support must not silently substitute an elastic stress update.
    MaterialPointState state;
    bool updateRejected = false;
    try {
        (void)superelastic->computeStress({0.0, 0.0, 0.0}, state);
    } catch (const std::logic_error&) {
        updateRejected = true;
    }
    require(updateRejected,
            "unimplemented superelastic constitutive update returned a misleading stress");
}
} // namespace

int main() {
    runSuperelasticMaterialReadTests();
    return 0;
}
