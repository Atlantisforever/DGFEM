#include "ShellSection.h"

#include <utility>

namespace DGFEM {

std::unique_ptr<Section> ShellSection::clone() const {
    auto copy = std::make_unique<ShellSection>(elsetName_, composite_);
    static_cast<Section&>(*copy) = *this;
    copy->setMaterialName(materialName_);
    copy->setThickness(thickness_);
    copy->setOffset(offset_);
    copy->setOrientation(orientation_);
    for (const auto* layer : layers_) copy->addLayer(*layer);
    return copy;
}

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

ShellSection::Layer& ShellSection::addLayer(const Layer& layer) {
    composite_ = true;
    layerStore_.push_back(std::make_unique<Layer>(layer));
    layers_.push_back(layerStore_.back().get());
    return *layers_.back();
}

ShellSection::Layer& ShellSection::addLayer(double thickness, int integrationPoints,
                                            std::string material, double angle,
                                            std::string name) {
    return addLayer(Layer(thickness, integrationPoints,
                          std::move(material), angle, std::move(name)));
}

double ShellSection::totalThickness() const {
    if (!composite_) return thickness_;
    double t = 0.0;
    for (const Layer* layer : layers_)
        if (layer) t += layer->thickness;
    return t;
}

} // namespace DGFEM


