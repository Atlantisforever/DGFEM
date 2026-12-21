#include "Surface.h"

#include <string>

namespace DGFEM {

Surface::Surface(std::string name, std::string type, int step, std::vector<std::string> data)
    : InteractionObject("SURFACE", std::move(name), step, std::move(data)), type_(std::move(type)) {}

const char* Surface::category() const { return "CONTACT"; }
std::string Surface::summary() const { return "type=" + type_ + ", data lines=" + std::to_string(data().size()); }

} // namespace DGFEM

