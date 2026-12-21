#include "OgdenMaterial.h"
namespace DGFEM {
OgdenMaterial::OgdenMaterial(std::string name) : HyperelasticMaterial(std::move(name)) {}
std::array<double, 3> OgdenMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


