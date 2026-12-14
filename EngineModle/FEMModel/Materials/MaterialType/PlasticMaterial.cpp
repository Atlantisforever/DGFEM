#include "PlasticMaterial.h"

#include "MaterialPointKinematics.h"
#include "../IntegrationPointState/PlasticMaterialPointState.h"

#include <cmath>
#include <stdexcept>

namespace DGFEM {

namespace {
struct PlaneStress {
    double mean, difference, shear;
    double equivalent() const { return std::hypot(mean, std::sqrt(3.) * difference, std::sqrt(3.) * shear); }
};

PlaneStress returnStress(const PlaneStress& trial, double pressureModulus, double shearModulus, double ratio) {
    const double deviatoric = 1. + 3. * shearModulus * ratio;
    return {trial.mean / (1. + pressureModulus * ratio), trial.difference / deviatoric, trial.shear / deviatoric};
}
}

PlasticMaterial::PlasticMaterial(std::string name, std::vector<std::array<double, 2>> hardening)
    : Material(std::move(name)), hardening_(std::move(hardening)) {}

double PlasticMaterial::yieldStress(double equivalentPlasticStrain) const {
    for (std::size_t i = 1; i < hardening_.size(); ++i) {
        const auto& right = hardening_[i];
        if (equivalentPlasticStrain > right[1]) continue;
        const auto& left = hardening_[i - 1];
        return left[0] + (right[0] - left[0]) * (equivalentPlasticStrain - left[1]) / (right[1] - left[1]);
    }
    return hardening_.back()[0];
}

void PlasticMaterial::updateSolidPoint(const MaterialPointKinematics& kin, MaterialPointState& trial) const {
    std::array<double, 6> dev;
    double* hist; // 三维 J2 更新只需要累计等效塑性应变
    double mean, norm, equiv, shear, low, high, mid, scale;

    if (!supportsSolidStress() || trial.historySize() != historySize())
        throw std::runtime_error("solid plasticity requires an isotropic hardening table and point history");
    solidElasticPredictor(kin, trial);
    hist = trial.history();
    mean = (trial.stress(0) + trial.stress(1) + trial.stress(2)) / 3.0;
    norm = 0.0;
    for (int c = 0; c < 6; ++c) {
        dev[c] = trial.stress(c) - (c < 3 ? mean : 0.0);
        norm += (c < 3 ? 1.0 : 2.0) * dev[c] * dev[c];
    }
    equiv = std::sqrt(1.5 * norm);
    if (!std::isfinite(equiv)) throw std::runtime_error("non-finite Mises trial stress");
    if (equiv <= yieldStress(hist[0])) return;

    // 后向欧拉径向返回。静水压力不变，硬化曲线允许跨越折点。
    shear = young() / (2.0 * (1.0 + poisson()));
    low = 0.0;
    high = equiv / (3.0 * shear);
    for (int n = 0; n < 48; ++n) {
        mid = 0.5 * (low + high);
        if (equiv - 3.0 * shear * mid > yieldStress(hist[0] + mid)) low = mid;
        else high = mid;
    }
    mid = 0.5 * (low + high);
    hist[0] += mid;
    scale = yieldStress(hist[0]) / equiv;
    for (int c = 0; c < 6; ++c) trial.setStress(c, scale * dev[c] + (c < 3 ? mean : 0.0));
}

std::array<double, 3> PlasticMaterial::computeStress(
    const std::array<double, 3>& strain, MaterialPointState& state) const {
    if (!supportsPlaneStress() || state.historySize() != historySize())
        throw std::runtime_error("plane stress plasticity requires an isotropic hardening table and point history");
    const double* history = state.history();
    const double shear = young() / (2. * (1. + poisson()));
    const double stiffness = young() / (1. - poisson() * poisson());
    const double e1 = strain[0] - history[1], e2 = strain[1] - history[2];
    const auto stress = returnPlanePoint({stiffness*(e1 + poisson()*e2),
                                         stiffness*(e2 + poisson()*e1),
                                         shear*(strain[2] - history[3])}, state);
    state.setStrain(strain.data());
    return stress;
}

std::array<double, 3> PlasticMaterial::updateMatPoint(const MaterialPointKinematics& kin,
                                                       MaterialPointState& state) const {
    if (kin.dt == 0.0) return {state.stress(0), state.stress(1), state.stress(2)};
    if (!supportsPlaneStress() || state.historySize() != historySize())
        throw std::runtime_error("plane stress plasticity requires an isotropic hardening table and point history");
    const auto trial = planeElasticTrial(kin, state);
    double* hist = state.history();
    // 塑性应变方向随截面转动。PEEQ 和厚向塑性应变保持其标量定义。
    const auto rot = rotatePlaneTensor({hist[1], hist[2], 0.5*hist[3]}, kin.planeRot);
    hist[1] = rot[0];
    hist[2] = rot[1];
    hist[3] = 2.0 * rot[2];
    return returnPlanePoint(trial, state);
}

std::array<double, 3> PlasticMaterial::returnPlanePoint(const std::array<double, 3>& stressTrial,
                                                         MaterialPointState& state) const {
    double* history = state.history();
    const double shear = young() / (2. * (1. + poisson()));
    const double pressure = young() / (2. * (1. - poisson()));
    const PlaneStress trial{0.5*(stressTrial[0] + stressTrial[1]),
                            0.5*(stressTrial[0] - stressTrial[1]), stressTrial[2]};
    if (!(pressure > 0. && shear > 0.) || !std::isfinite(trial.equivalent()))
        throw std::runtime_error("invalid plane stress trial state");
    PlaneStress updated = trial;
    if (trial.equivalent() > yieldStress(history[0])) {
        // Plane-stress backward Euler return. Solve for dPEEQ / von Mises stress.
        double low = 0., high = 1. / shear;
        updated = returnStress(trial, pressure, shear, high);
        while (updated.equivalent() > yieldStress(history[0] + high * updated.equivalent())) {
            high *= 2.;
            if (!std::isfinite(high)) throw std::runtime_error("unable to bracket the plane stress return");
            updated = returnStress(trial, pressure, shear, high);
        }
        for (int iteration = 0; iteration < 48; ++iteration) {
            const double mid = 0.5 * (low + high);
            updated = returnStress(trial, pressure, shear, mid);
            const double q = updated.equivalent();
            if (q > yieldStress(history[0] + mid * q)) low = mid;
            else high = mid;
        }
        updated = returnStress(trial, pressure, shear, high);
        history[0] += high * updated.equivalent();
        history[1] += 0.5 * high * (updated.mean + 3. * updated.difference);
        history[2] += 0.5 * high * (updated.mean - 3. * updated.difference);
        history[3] += 3. * high * updated.shear;
        history[4] -= high * updated.mean;
    }
    const std::array<double, 3> stress{updated.mean + updated.difference, updated.mean - updated.difference, updated.shear};
    state.setStress(stress.data());
    return stress;
}

double PlasticMaterial::thicknessLogStrain(const std::array<double, 3>& stress,
                                           const MaterialPointState& state) const {
    double plast; // 本构历史中的厚度塑性对数应变

    plast = state.historySize() == historySize() ? state.history()[4] : 0.;
    return plast + Material::thicknessLogStrain(stress, state);
}

std::unique_ptr<MaterialPointState> PlasticMaterial::createPointState() const {
    return std::make_unique<PlasticMaterialPointState>();
}

} // namespace DGFEM


