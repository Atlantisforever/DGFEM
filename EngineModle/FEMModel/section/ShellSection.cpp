#include "ShellSection.h"

#include <utility>

namespace DGFEM {

ShellSection::ShellSection(std::string elsetName, std::string materialName, double thickness)
    : Section("SECTION_" + elsetName),
      elsetName_(std::move(elsetName)),
      materialName_(std::move(materialName)),
      thickness_(thickness),
      composite_(false) {}

ShellSection::ShellSection(std::string elsetName, bool composite)
    : Section("SECTION_" + elsetName),
      elsetName_(std::move(elsetName)),
      thickness_(0.0),
      composite_(composite) {}

void ShellSection::addLayer(Layer layer) {
    composite_ = true;
    layers_.push_back(std::move(layer));
}

void ShellSection::addLayer(double thickness, int integrationPoints,
                            std::string material, double angle, std::string name) {
    addLayer(Layer(thickness, integrationPoints,
                   std::move(material), angle, std::move(name)));
}

double ShellSection::totalThickness() const {
    if (!composite_) return thickness_;
    double t = 0.0;
    for (const Layer& layer : layers_) t += layer.thickness;
    return t;
}

} // namespace DGFEM
