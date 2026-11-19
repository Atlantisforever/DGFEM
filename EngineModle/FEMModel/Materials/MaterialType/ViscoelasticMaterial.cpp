#include "ViscoelasticMaterial.h"
namespace DGFEM {
ViscoelasticMaterial::ViscoelasticMaterial(std::string name) : Material(std::move(name)) {}
std::array<double, 3> ViscoelasticMaterial::computeStress(const std::array<double, 3>&, MaterialPointState&) const { return {0.0, 0.0, 0.0}; }
}


