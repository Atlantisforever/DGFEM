#include "MooneyRivlinMaterial.h"
namespace DGFEM {
MooneyRivlinMaterial::MooneyRivlinMaterial(std::string name) : HyperelasticMaterial(std::move(name)) {}
std::array<double, 3> MooneyRivlinMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


