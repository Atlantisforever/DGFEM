#include "HyperelasticMaterial.h"
namespace DGFEM {
HyperelasticMaterial::HyperelasticMaterial(std::string name) : Material(std::move(name)) {}
std::array<double, 3> HyperelasticMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


