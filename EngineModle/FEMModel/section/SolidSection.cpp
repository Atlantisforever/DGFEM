#include "SolidSection.h"

#include <utility>

namespace DGFEM {

SolidSection::SolidSection(std::string elsetName, std::string materialName, double thickness)
    : Section("SECTION_" + elsetName),
      elsetName_(std::move(elsetName)),
      materialName_(std::move(materialName)),
      thickness_(thickness) {}

} // namespace DGFEM


