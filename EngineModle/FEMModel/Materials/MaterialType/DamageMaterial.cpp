#include "DamageMaterial.h"
namespace DGFEM {
DamageMaterial::DamageMaterial(std::string name) : Material(std::move(name)) {}
std::array<double, 3> DamageMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


