#include "SurfaceInteraction.h"

#include <string>

namespace DGFEM {

SurfaceInteraction::SurfaceInteraction(std::string name, int step, std::vector<std::string> data)
    : InteractionObject("SURFACE INTERACTION", std::move(name), step, std::move(data)) {}

const char* SurfaceInteraction::category() const { return "CONTACT"; }
std::string SurfaceInteraction::summary() const { return "property definition, data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

