#include "SolverFactory.h"

#include "ExplicitDynamics/ExplicitSolver.h"
#include "Static/StaticSolver.h"
#include "Generic/GenericSolver.h"
#include "Buckle/BuckleSolver.h"
#include "CoupledThermalElectrical/CoupledThermalElectricalSolver.h"
#include "CoupledTemperatureDisplacement/CoupledTemperatureDisplacementSolver.h"
#include "Frequency/FrequencySolver.h"
#include "HeatTransfer/HeatTransferSolver.h"
#include "Geostatic/GeostaticSolver.h"
#include "Magnetostatic/MagnetostaticSolver.h"
#include "Electromagnetic/ElectromagneticSolver.h"
#include "Soils/SoilsSolver.h"
#include "Visco/ViscoSolver.h"
#include "SteadyStateDynamics/SteadyStateDynamicsSolver.h"

namespace DGFEM {

std::unique_ptr<Solver> createSolver(Step::Type type) {
    switch (type) {
        case Step::Type::ExplicitDynamic: return std::make_unique<ExplicitSolver>();
        case Step::Type::Static:          return std::make_unique<StaticSolver>();
        case Step::Type::Generic:         return std::make_unique<GenericSolver>();
        case Step::Type::Buckle:          return std::make_unique<BuckleSolver>();
        case Step::Type::CoupledThermalElectrical: return std::make_unique<CoupledThermalElectricalSolver>();
        case Step::Type::CoupledTemperatureDisplacement: return std::make_unique<CoupledTemperatureDisplacementSolver>();
        case Step::Type::Frequency: return std::make_unique<FrequencySolver>();
        case Step::Type::HeatTransfer: return std::make_unique<HeatTransferSolver>();
        case Step::Type::Geostatic: return std::make_unique<GeostaticSolver>();
        case Step::Type::Magnetostatic: return std::make_unique<MagnetostaticSolver>();
        case Step::Type::Electromagnetic: return std::make_unique<ElectromagneticSolver>();
        case Step::Type::Soils: return std::make_unique<SoilsSolver>();
        case Step::Type::Visco: return std::make_unique<ViscoSolver>();
        case Step::Type::SteadyStateDynamics: return std::make_unique<SteadyStateDynamicsSolver>();
        default:                          return nullptr;
    }
}

} // namespace DGFEM


