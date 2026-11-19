#include "UserMaterial.h"
namespace DGFEM {
UserMaterial::UserMaterial(std::string name) : Material(std::move(name)) {}
std::array<double, 3> UserMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


