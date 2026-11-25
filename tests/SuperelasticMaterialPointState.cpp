#include "Core/MaterialPointState.h"
#include "EngineModle/FEMModel/Materials/MaterialType/SuperelasticMaterial.h"
#include "EngineModle/FEMModel/Materials/IntegrationPointState/SuperelasticMaterialPointState.h"

#include <memory>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>
#include <iostream>

namespace {
using namespace DGFEM;

void runSuperelasticMaterialReadTests();

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void superelasticMaterialPointStateTestBody() {
    const SuperelasticParameters parameters;
    const SuperelasticMaterial material("M", parameters);

    require(material.kind() == "SUPERELASTIC (PARAMETERS ONLY)", "kind mismatch");
    require(material.historySize() == 1, "superelastic history size is not 1");

    auto state = material.createPointState();
    auto* typedState = dynamic_cast<SuperelasticMaterialPointState*>(state.get());
    require(typedState != nullptr,
            "SuperelasticMaterial::createPointState returned wrong state type");
    require(state->stateKind() == "SuperelasticMaterialPointState", "state kind mismatch");
    state->setHistorySize(material.historySize());
    require(state->historySize() == 1, "point-state history size is not 1");
    require(typedState->martensiteFraction() == 0.0, "initial martensite fraction is not zero");

    typedState->setMartensiteFraction(0.25);
    require(typedState->martensiteFraction() == 0.25, "martensite fraction was not stored");
    require(state->material() == &material,
            "point state is not bound to the superelastic material");
}

void runSuperelasticMaterialPointStateTests() {
    runSuperelasticMaterialReadTests();
    try {
        superelasticMaterialPointStateTestBody();
    } catch (const std::exception& error) {
        std::cerr << "SuperelasticMaterialPointState test failure: " << error.what() << '\n';
        throw;
    }
}

} // namespace
