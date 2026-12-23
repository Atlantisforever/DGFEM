#include "MaterialPointState.h"
#include "Material.h"

#include <cassert>
#include <cmath>
#include <stdexcept>
#include <typeinfo>

namespace DGFEM {

std::unique_ptr<MaterialPointState> MaterialPointState::makeTrial() const {
    if (!material_) throw std::runtime_error("missing integration-point material");
    auto trial = material_->createPointState();
    if (!trial || typeid(*trial.get()) != typeid(*this))
        throw std::runtime_error("material factory returned the wrong trial point type");

    trial->strain_ = strain_;
    trial->stress_ = stress_;
    trial->history_ = history_;
    trial->plasticWorkIncrement_ = plasticWorkIncrement_;
    trial->setOwner(element_, localIndex_);
    trial->setMaterial(material_);
    trial->detJ_ = detJ_;
    trial->naturalCoords_ = naturalCoords_;
    trial->weight_ = weight_;
    trial->copyExtra(*this);
    return trial;
}

void MaterialPointState::commitTrial(MaterialPointState& trial) noexcept {
    assert(typeid(trial) == typeid(*this) && trial.bindingMatches(element_, localIndex_) &&
           trial.material_ == material_);
    strain_.swap(trial.strain_);
    stress_.swap(trial.stress_);
    history_.swap(trial.history_);
    plasticWorkIncrement_ = trial.plasticWorkIncrement_;
    detJ_ = trial.detJ_;
    commitExtra(trial);
}

void MaterialPointState::setStrain(const double* e3) {
    for (int c = 0; c < kNumPlaneComps; ++c) strain_[static_cast<size_t>(c)] = e3[c];
}

void MaterialPointState::strainTo(double* out3) const {
    for (int c = 0; c < kNumPlaneComps; ++c) out3[c] = strain_[static_cast<size_t>(c)];
}

void MaterialPointState::setStress(const double* s3) {
    for (int c = 0; c < kNumPlaneComps; ++c) stress_[static_cast<size_t>(c)] = s3[c];
}

void MaterialPointState::stressTo(double* out3) const {
    for (int c = 0; c < kNumPlaneComps; ++c) out3[c] = stress_[static_cast<size_t>(c)];
}

void MaterialPointState::clear() {
    for (double& e : strain_) e = 0.0;
    for (double& s : stress_) s = 0.0;
    for (double& h : history_) h = 0.0;
    plasticWorkIncrement_ = 0.0;
}

double MaterialPointState::vonMises() const {
    // 平面应力: sqrt(s11^2 - s11*s22 + s22^2 + 3*s12^2)
    const double s11 = stress_[0], s22 = stress_[1], s12 = stress_[2];
    return std::sqrt(s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12);
}

} // namespace DGFEM


