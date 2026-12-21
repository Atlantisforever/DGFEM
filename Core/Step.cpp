#include "Step.h"

namespace DGFEM {

std::string Step::typeName() const {
    switch (type_) {
        case Type::Static:          return "STATIC";
        case Type::ExplicitDynamic: return "DYNAMIC, EXPLICIT";
        case Type::Buckle:          return "BUCKLE";
        case Type::CoupledThermalElectrical: return "COUPLED THERMAL-ELECTRICAL";
        case Type::CoupledTemperatureDisplacement: return "COUPLED TEMPERATURE-DISPLACEMENT";
        case Type::Frequency: return "FREQUENCY";
        case Type::HeatTransfer: return "HEAT TRANSFER";
        case Type::Geostatic: return "GEOSTATIC";
        case Type::Magnetostatic: return "MAGNETOSTATIC";
        case Type::Electromagnetic: return "ELECTROMAGNETIC";
        case Type::Soils: return "SOILS";
        case Type::Visco: return "VISCO";
        case Type::SteadyStateDynamics: return "STEADY STATE DYNAMIC";
        case Type::Generic:         return analysisKeyword_.empty() ? "GENERIC" : analysisKeyword_;
        default:                    return "UNKNOWN";
    }
}

void Step::addNodeOutputVars(std::vector<std::string> vars) {
    for (auto& v : vars) nodeOutVars_.push_back(std::move(v));
}

void Step::addElementOutputVars(std::vector<std::string> vars) {
    for (auto& v : vars) elemOutVars_.push_back(std::move(v));
}

void Step::addEnergyOutputVars(std::vector<std::string> vars) {
    energyOutVars_.insert(energyOutVars_.end(), vars.begin(), vars.end());
}

} // namespace DGFEM


