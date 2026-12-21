#include "AmplitudeFactory.h"

#include "TabularAmplitude.h"
#include "EquallySpacedAmplitude.h"
#include "SmoothStepAmplitude.h"
#include "PeriodicAmplitude.h"
#include "ModulatedAmplitude.h"
#include "DecayAmplitude.h"
#include "SolutionDependentAmplitude.h"

#include <cctype>
#include <utility>

namespace DGFEM {

namespace {
std::string toUpperLocal(std::string s) {
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
} // namespace

std::unique_ptr<Amplitude> createAmplitude(const std::string& definition,
                                           std::string name,
                                           double fixedInterval,
                                           double begin,
                                           double smooth) {
    const std::string d = toUpperLocal(definition);
    if (d.empty() || d == "TABULAR")
        return std::make_unique<TabularAmplitude>(std::move(name));
    if (d == "EQUALLY SPACED")
        return std::make_unique<EquallySpacedAmplitude>(std::move(name), fixedInterval, begin);
    if (d == "SMOOTH STEP")
        return std::make_unique<SmoothStepAmplitude>(std::move(name), smooth);
    if (d == "PERIODIC")
        return std::make_unique<PeriodicAmplitude>(std::move(name));
    if (d == "MODULATED")
        return std::make_unique<ModulatedAmplitude>(std::move(name));
    if (d == "DECAY")
        return std::make_unique<DecayAmplitude>(std::move(name));
    if (d == "SOLUTION DEPENDENT")
        return std::make_unique<SolutionDependentAmplitude>(std::move(name));
    return nullptr;   // BUBBLE / USER / ACTUATOR / 未知定义
}

} // namespace DGFEM


