#include "Material.h"

#include "MaterialPointKinematics.h"
#include "MaterialPointState.h"
#include <cmath>
#include <stdexcept>

namespace DGFEM {
namespace {

std::array<std::array<double, 3>, 3> halfSpin(const MaterialPointKinematics& kin) {
    std::array<std::array<double, 3>, 3> spin{}, rot{};
    double angle, sinc, cosc;

    // 半次 Jaumann 旋转。反对称生成元取中点速度梯度的旋量。
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            spin[i][j] = 0.25 * kin.dt * (kin.velocityGradient[i][j] - kin.velocityGradient[j][i]);
        }
    }
    angle = std::hypot(spin[2][1], spin[0][2], spin[1][0]);
    if (!std::isfinite(angle)) throw std::runtime_error("non-finite solid material spin");
    sinc = angle == 0.0 ? 1.0 : std::sin(angle) / angle;
    cosc = angle == 0.0 ? 0.5 : 2.0 * std::pow(std::sin(0.5 * angle) / angle, 2);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            rot[i][j] = (i == j ? 1.0 : 0.0) + sinc * spin[i][j];
            for (int k = 0; k < 3; ++k) rot[i][j] += cosc * spin[i][k] * spin[k][j];
        }
    }
    return rot;
}

std::array<double, 6> rotateSym(const std::array<double, 6>& val,
                               const std::array<std::array<double, 3>, 3>& rot) {
    const int slot[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
    std::array<std::array<double, 3>, 3> prod{};
    std::array<double, 6> result{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) prod[i][j] += rot[i][k] * val[slot[k][j]];
    for (int i = 0; i < 3; ++i)
        for (int j = i; j < 3; ++j)
            for (int k = 0; k < 3; ++k) result[slot[i][j]] += prod[i][k] * rot[j][k];
    return result;
}

} // namespace

std::array<double, 3> Material::updateMatPointShell(const MaterialPointKinematics& kin,
                                                    MaterialPointState& state) const {
    // 默认路径供使用总应变的材料。客观率材料在派生类实现增量更新。
    return computeStress(kin.strain, state);
}

std::array<double, 3> Material::rotatePlaneTensor(const std::array<double, 3>& value, double angle) {
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const double cc = c*c, ss = s*s, cs = c*s;
    const double x = value[0], y = value[1], xy = value[2];
    return {cc*x + ss*y - 2.0*cs*xy, ss*x + cc*y + 2.0*cs*xy, cs*(x-y) + (cc-ss)*xy};
}

std::array<double, 3> Material::planeElasticTrial(const MaterialPointKinematics& kin,
                                                  MaterialPointState& state) const {
    const double nu = poisson();
    const double stiffness = young() / (1.0 - nu*nu);
    const double shear = young() / (2.0 * (1.0 + nu));
    const auto& incr = kin.strainIncrement;
    // 半步应变增量和步初状态分别旋转至步末切向基。剪应变以张量量旋转。
    const auto de = rotatePlaneTensor({incr[0], incr[1], 0.5*incr[3]}, kin.midPlaneRot);
    auto strain = rotatePlaneTensor({state.strain(0), state.strain(1), 0.5*state.strain(2)}, kin.planeRot);
    auto stress = rotatePlaneTensor({state.stress(0), state.stress(1), state.stress(2)}, kin.planeRot);
    stress[0] += stiffness * (de[0] + nu*de[1]);
    stress[1] += stiffness * (de[1] + nu*de[0]);
    stress[2] += 2.0 * shear * de[2];
    for (int i = 0; i < 3; ++i) {
        strain[i] = (strain[i]+de[i]) * (i == 2 ? 2.0 : 1.0);
        if (!std::isfinite(stress[i]) || !std::isfinite(strain[i]))
            throw std::runtime_error("non-finite plane stress material state");
    }
    state.setStrain(strain.data());
    return stress;
}

void Material::mapShell(MaterialPointState& point, double angle) const {
    if (historySize()!=0) throw std::runtime_error("shell history transfer unavailable");
    mapPlane(point,angle);
}

void Material::mapPlane(MaterialPointState& point, double angle) {
    const auto stress = rotatePlaneTensor({point.stress(0),point.stress(1),point.stress(2)},angle);
    auto strain = rotatePlaneTensor({point.strain(0),point.strain(1),.5*point.strain(2)},angle);
    strain[2]*=2.;
    point.setStress(stress.data());
    point.setStrain(strain.data());
}

void Material::updateMatPointSolid(const MaterialPointKinematics&, MaterialPointState&) const {
    throw std::runtime_error("three-dimensional stress update is unavailable for material '" + name() + "'");
}

void Material::solidElasticPredictor(const MaterialPointKinematics& kin, MaterialPointState& trial) const {
    std::array<double, 6> stress, strain;
    std::array<std::array<double, 3>, 3> rot;
    double shear, lambda, trace, factor;

    shear = young() / (2.0 * (1.0 + poisson()));
    lambda = 2.0 * shear * poisson() / (1.0 - 2.0 * poisson());
    if (!std::isfinite(shear) || !std::isfinite(lambda) || young() <= 0.0 ||
        poisson() <= -1.0 || poisson() >= 0.5)
        throw std::runtime_error("invalid isotropic solid elastic constants");
    for (int c = 0; c < 6; ++c) {
        stress[c] = trial.stress(c);
        strain[c] = trial.strain(c) * (c < 3 ? 1.0 : 0.5);
    }
    rot = halfSpin(kin);
    stress = rotateSym(stress, rot);
    strain = rotateSym(strain, rot);
    trace = kin.strainIncrement[0] + kin.strainIncrement[1] + kin.strainIncrement[2];
    for (int c = 0; c < 6; ++c) {
        factor = c < 3 ? 1.0 : 0.5;
        stress[c] += 2.0 * shear * kin.strainIncrement[c] * factor;
        if (c < 3) stress[c] += lambda * trace;
        strain[c] += kin.strainIncrement[c] * factor;
    }
    stress = rotateSym(stress, rot);
    strain = rotateSym(strain, rot);
    for (int c = 0; c < 6; ++c) {
        if (!std::isfinite(stress[c]) || !std::isfinite(strain[c]))
            throw std::runtime_error("non-finite solid material trial state");
        trial.setStress(c, stress[c]);
        trial.setStrain(c, strain[c] * (c < 3 ? 1.0 : 2.0));
    }
}

// 默认创建基类积分点状态；弹性/塑性等派生材料经重载返回各自的
// 积分点状态子类（多态工厂，见 ElasticMaterial 等）
std::unique_ptr<MaterialPointState> Material::createPointState() const {
    return std::make_unique<MaterialPointState>();
}

std::optional<double> Material::evalPoint(const MaterialPointState&,
                                          MaterialPointState&, double) const {
    throw std::runtime_error("explicit constitutive update is unavailable for material '" + name() + "'");
}

} // namespace DGFEM


