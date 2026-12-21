#include "CreepMaterial.h"
namespace DGFEM {
CreepMaterial::CreepMaterial(std::string name) : Material(std::move(name)) {}
std::array<double, 3> CreepMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


