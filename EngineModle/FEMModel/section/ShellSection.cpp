#include "ShellSection.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace DGFEM {

std::unique_ptr<Section> ShellSection::clone() const {
    auto copy = std::make_unique<ShellSection>(elsetName_, composite_);
    static_cast<Section&>(*copy) = *this;
    copy->setMaterialName(materialName_);
    copy->setThickness(thickness_);
    copy->setIntegrationPointsThroughThickness(integrationPointsThroughThickness_);
    copy->setIntegrationRule(integrationRule_);
    copy->setUsesNodalThickness(usesNodalThickness_);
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
                                              std::string name, std::string orientation) {
    return addLayer(Layer(thickness, integrationPoints,
                          std::move(material), angle, std::move(name),
                          std::move(orientation)));
}

void ShellSection::setIntegrationPointsThroughThickness(int points) {
    if (points <= 0)
        throw std::invalid_argument("Shell section integration-point count must be positive");
    integrationPointsThroughThickness_ = points;
}

int ShellSection::temperatureDofCount() const {
    if (integrationRule_ != IntegrationRule::Simpson)
        throw std::logic_error(
            "Thermally coupled shell elements require Simpson section integration");

    if (!composite_) {
        if (integrationPointsThroughThickness_ < 3 ||
            integrationPointsThroughThickness_ > 19 ||
            integrationPointsThroughThickness_ % 2 == 0)
            throw std::logic_error(
                "Thermally coupled homogeneous shell sections require an odd 3..19 "
                "through-thickness integration-point count");
        return integrationPointsThroughThickness_;
    }

    if (layers_.empty())
        throw std::logic_error("Thermally coupled composite shell section has no layers");

    const bool allSinglePoint = std::all_of(layers_.begin(), layers_.end(),
        [](const Layer* layer) { return layer && layer->integrationPoints == 1; });
    if (allSinglePoint) {
        if (layers_.size() > 20)
            throw std::logic_error("Composite shell temperature DOF count exceeds 20");
        return static_cast<int>(layers_.size());
    }

    int temperaturePoints = 1;
    for (const Layer* layer : layers_) {
        if (!layer || layer->integrationPoints < 1)
            throw std::logic_error(
                "Composite shell layer has an invalid integration-point count");
        if (layer->integrationPoints == 1)
            throw std::logic_error(
                "Mixed one-point and multi-point composite shell thermal layouts are unsupported");
        if (layer->integrationPoints < 3 || layer->integrationPoints > 19 ||
            layer->integrationPoints % 2 == 0)
            throw std::logic_error(
                "Thermally coupled composite shell layers require odd 3..19 "
                "through-thickness integration-point counts");
        temperaturePoints += layer->integrationPoints - 1;
        if (temperaturePoints > 20)
            throw std::logic_error("Composite shell temperature DOF count exceeds 20");
    }
    return temperaturePoints;
}

double ShellSection::totalThickness() const {
    if (!composite_) return thickness_;
    double t = 0.0;
    for (const Layer* layer : layers_)
        if (layer) t += layer->thickness;
    return t;
}

std::vector<double> ShellSection::layerThicknessesForTotal(double totalThickness) const {
    if (!std::isfinite(totalThickness) || totalThickness <= 0.0)
        throw std::invalid_argument("Shell total thickness must be positive and finite");
    if (!composite_) return {totalThickness};

    const double nominalTotal = this->totalThickness();
    if (!std::isfinite(nominalTotal) || nominalTotal <= 0.0 || layers_.empty())
        throw std::logic_error("Composite shell section has no valid nominal ply thicknesses");

    std::vector<double> scaled;
    scaled.reserve(layers_.size());
    for (const Layer* layer : layers_) {
        if (!layer || !std::isfinite(layer->thickness) || layer->thickness <= 0.0)
            throw std::logic_error("Composite shell section contains an invalid ply thickness");
        const double layerThickness = (layer->thickness / nominalTotal) * totalThickness;
        if (!std::isfinite(layerThickness) || layerThickness <= 0.0)
            throw std::domain_error("Scaled composite shell ply thickness is not positive and finite");
        scaled.push_back(layerThickness);
    }
    return scaled;
}

} // namespace DGFEM


