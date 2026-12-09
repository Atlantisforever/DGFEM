#include "PlasticMaterial.h"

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

std::array<double, 3> PlasticMaterial::computeStress(
    const std::array<double, 3>& strain, MaterialPointState& state) const {
    if (!supportsPlaneStress() || state.historySize() != historySize())
        throw std::runtime_error("plane stress plasticity requires an isotropic hardening table and point history");
    double* history = state.history();
    const double shear = young() / (2. * (1. + poisson()));
    const double pressure = young() / (2. * (1. - poisson()));
    const double e1 = strain[0] - history[1], e2 = strain[1] - history[2];
    const PlaneStress trial{pressure * (e1 + e2), shear * (e1 - e2), shear * (strain[2] - history[3])};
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
    state.setStrain(strain.data());
    state.setStress(stress.data());
    return stress;
}

std::unique_ptr<MaterialPointState> PlasticMaterial::createPointState() const {
    return std::make_unique<PlasticMaterialPointState>();
}

} // namespace DGFEM


