#include "NeoHookeanMaterial.h"
namespace DGFEM {
NeoHookeanMaterial::NeoHookeanMaterial(std::string name) : HyperelasticMaterial(std::move(name)) {}
std::array<double, 3> NeoHookeanMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


