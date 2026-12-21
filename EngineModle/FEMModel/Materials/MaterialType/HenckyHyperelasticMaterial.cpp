#include "HenckyHyperelasticMaterial.h"
namespace DGFEM {
HenckyHyperelasticMaterial::HenckyHyperelasticMaterial(std::string name) : HyperelasticMaterial(std::move(name)) {}
std::array<double, 3> HenckyHyperelasticMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


