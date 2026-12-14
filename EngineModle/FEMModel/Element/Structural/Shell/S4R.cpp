#include "S4R.h"
#include "../../../Boundary/Load.h"

#include "../../../../../Core/BulkViscosity.h"
#include "../../../../../Core/Material.h"
#include "../../../../../Core/MaterialPointKinematics.h"
#include "../../../../../Core/Node.h"
#include "../../../../../Core/Section.h"
#include "../../../../../Core/Step.h"
#include "../../../../../Core/TimeControl.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace DGFEM {
namespace {

// 每行是边的两个局部节点下标，前两条沿 ξ，后两条沿 η。
constexpr int sidePairs[4][2]{{0, 1}, {3, 2}, {0, 3}, {1, 2}};

std::array<double, 3> operator+(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2]};
}
std::array<double, 3> operator-(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
std::array<double, 3> operator*(double s, const std::array<double, 3>& a) {
    return {s*a[0], s*a[1], s*a[2]};
}
double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
std::array<double, 3> cross(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double length(const std::array<double, 3>& a) { return std::hypot(a[0], a[1], a[2]); }

std::array<double, 3> unit(const std::array<double, 3>& a) {
    double norm; // 输入矢量 a 的长度

    norm = length(a);
    if (!(norm > 0.) || !std::isfinite(norm)) throw std::runtime_error("degenerate shell surface");
    return (1. / norm) * a;
}

} // namespace

double S4R::hourglassStiffness(double youngModulus, double thickness) const {
    return .125 * youngModulus * thickness;
}

double S4R::characteristicLength(const double* coords) const {
    double area; // 由节点空间坐标 coords 计算的中面面积

    area = surfaceArea(coords);
    return std::sqrt(area);
}

void S4R::validateForceInputs(const Step& step, const TimeControl* clock) const {
    if (!clock || !topologyBound() || !integrationPointsValid() || integrationPoints().empty())
        throw std::runtime_error("finite-strain shell force evaluation requires initialized topology and material points");
    if (!step.nlgeom()) throw std::runtime_error("small-deformation shell kinematics are not yet implemented");
    if (!std::isfinite(clock->usedDt()) || clock->usedDt() < 0. ||
        !std::isfinite(clock->currentTime()) || !std::isfinite(clock->analysisTime()))
        throw std::runtime_error("invalid time for finite-strain shell material point update");
}

const Material& S4R::shellMaterial(const Material* material) const {
    const Section* sec; // 绑定到单元的截面，通过虚函数查询壳截面属性

    sec = section();
    if (!sec || sec->integrationPointsThroughThickness() <= 0 || sec->composite() || sec->hasOrientation())
        throw std::runtime_error("finite-strain shell explicit requires a homogeneous isotropic shell section");
    if (!material || !material->supportsPlaneStress())
        throw std::runtime_error("finite-strain shell explicit requires isotropic elasticity or isotropic J2 hardening");
    if (!(material->density() > 0. && material->young() > 0. && material->poisson() > -1.
          && material->poisson() < .5) || !std::isfinite(material->young()) || !std::isfinite(material->density()))
        throw std::runtime_error("invalid density or elastic constants for finite-strain shell");
    return *material;
}

std::array<std::array<double, 3>, S4R::kNumNodes> S4R::referenceCoordinates() const {
    std::array<std::array<double, 3>, kNumNodes> coords; // [局部节点][空间分量]，参考构形
    const Node* n; // 正在读取的局部节点，a 为其下标

    if (!topologyBound()) throw std::runtime_error("finite-strain shell requires bound nodes");
    for (int a = 0; a < kNumNodes; ++a) {
        n = node(a);
        coords[a] = {n->x(), n->y(), n->z()};
    }
    return coords;
}

std::array<std::array<double, 3>, S4R::kNumNodes> S4R::currentCoordinates(
    const std::array<std::array<double, 3>, kNumNodes>& reference) const {
    std::array<std::array<double, 3>, kNumNodes> coords; // 当前构形的节点坐标
    const Node* n; // 正在读取的局部节点
    std::array<double, 3> disp; // 当前节点的平动位移

    for (int a = 0; a < kNumNodes; ++a) {
        n = node(a);
        disp = {n->dof(0), n->dof(1), n->dof(2)};
        coords[a] = reference[a] + disp;
    }
    return coords;
}

std::array<std::array<double, 3>, S4R::kNumNodes> S4R::nodalRotations() const {
    std::array<std::array<double, 3>, kNumNodes> rotations; // 各节点的转动向量
    const Node* n; // 正在读取的局部节点

    for (int a = 0; a < kNumNodes; ++a) {
        n = node(a);
        rotations[a] = {n->dof(3), n->dof(4), n->dof(5)};
    }
    return rotations;
}

std::array<double, 3> S4R::interpolate(
    const std::array<std::array<double, 3>, kNumNodes>& values,
    const std::array<double, kNumNodes>& weights) {
    std::array<double, 3> result; // 节点矢量 values 按 weights 加权后的插值

    result = {};
    for (int a = 0; a < kNumNodes; ++a) result = result + weights[a] * values[a];
    return result;
}

std::array<std::array<double, 3>, 2> S4R::tangentsOf(
    const std::array<std::array<double, 3>, kNumNodes>& coordinates,
    const std::array<std::array<double, kNumNodes>, 2>& derivatives) {
    std::array<double, 3> xi; // 壳面位置对 ξ 的偏导数
    std::array<double, 3> eta; // 壳面位置对 η 的偏导数

    xi = interpolate(coordinates, derivatives[0]);
    eta = interpolate(coordinates, derivatives[1]);
    return {xi, eta};
}

std::array<std::array<double, 3>, 3> S4R::tangentBasis(const std::array<std::array<double, 3>, 2>& tangents) {
    std::array<double, 3> x; // 第一单位切向基，由 ξ 切向量归一化得到
    std::array<double, 3> areaVector; // 两个参数切向量的叉积，有向面积矢量
    std::array<double, 3> normal; // 壳面单位法向
    std::array<double, 3> y; // 第二单位切向基，由法向与第一切向基叉乘得到
    double etaAlongY; // η 切向量在第二切向基上的投影，用于判断映射是否退化

    x = unit(tangents[0]);
    areaVector = cross(tangents[0], tangents[1]);
    normal = unit(areaVector);
    y = cross(normal, x);
    etaAlongY = dot(y, tangents[1]);
    if (!(etaAlongY > 1e-12 * length(tangents[1])))
        throw std::runtime_error("singular shell surface Jacobian");
    return {x, y, normal};
}

std::array<double, 3> S4R::tangentJacobian(
    const std::array<std::array<double, 3>, 2>& tangents,
    const std::array<std::array<double, 3>, 3>& basis) {
    double xiAlongX; // ξ 切向量在第一切向基上的投影
    double etaAlongX; // η 切向量在第一切向基上的投影
    double etaAlongY; // η 切向量在第二切向基上的投影

    xiAlongX = length(tangents[0]);
    etaAlongX = dot(basis[0], tangents[1]);
    etaAlongY = dot(basis[1], tangents[1]);
    return {xiAlongX, etaAlongX, etaAlongY};
}

std::array<std::array<double, S4R::kNumNodes>, 2> S4R::cartesianGradients(
    const std::array<std::array<double, kNumNodes>, 2>& derivatives,
    const std::array<double, 3>& jacobian) {
    std::array<std::array<double, kNumNodes>, 2> gradient; // [正交切向方向][节点] 的形函数导数

    for (int a = 0; a < kNumNodes; ++a) {
        gradient[0][a] = derivatives[0][a] / jacobian[0];
        gradient[1][a] = (derivatives[1][a] - jacobian[1] * gradient[0][a]) / jacobian[2];
    }
    return gradient;
}

std::array<std::array<double, 3>, S4R::kNumNodes> S4R::referenceDirectors(
    const std::array<std::array<double, 3>, kNumNodes>& coordinates) const {
    // 四个角点的参数坐标 [ξ, η]，顺序与单元节点连接一致。
    constexpr std::array<double, 2> corners[]{{-1., -1.}, {1., -1.}, {1., 1.}, {-1., 1.}};
    std::array<std::array<double, 3>, kNumNodes> directors; // 各节点的参考厚度指向
    std::array<std::array<double, kNumNodes>, 2> derivs; // 当前角点的形函数自然导数
    std::array<std::array<double, 3>, 2> tangents; // 当前角点的 ξ、η 切向量，各有 3 个空间分量
    std::array<std::array<double, 3>, 3> basis; // 当前角点的两条正交单位切向和单位法向

    for (int a = 0; a < kNumNodes; ++a) {
        derivs = naturalGradients(corners[a][0], corners[a][1]);
        tangents = tangentsOf(coordinates, derivs);
        basis = tangentBasis(tangents);
        directors[a] = basis[2];
    }
    return directors;
}

std::array<double, 3> S4R::rotate(const std::array<double, 3>& value, const std::array<double, 3>& rotation) {
    double angle; // 转动向量 rotation 的模长，即转角
    std::array<double, 3> axis; // 归一化后的转动轴

    angle = length(rotation);
    if (angle < 1e-10) return value + cross(rotation, value);
    axis = (1. / angle) * rotation;
    return std::cos(angle) * value + std::sin(angle) * cross(axis, value)
        + (1. - std::cos(angle)) * dot(axis, value) * axis;
}

std::array<std::array<double, 3>, S4R::kNumNodes> S4R::currentDirectors(
    const std::array<std::array<double, 3>, kNumNodes>& reference,
    const std::array<std::array<double, 3>, kNumNodes>& rotations) {
    std::array<std::array<double, 3>, kNumNodes> directors; // 经节点转动更新后的厚度指向

    for (int a = 0; a < kNumNodes; ++a) directors[a] = rotate(reference[a], rotations[a]);
    return directors;
}

void S4R::validateDirectorOrientation(
    const std::array<double, 3>& center,
    const std::array<double, 3>& normal) {
    if (dot(center, normal) <= 0.)
        throw std::runtime_error("shell midsurface orientation inverted relative to its director");
}

std::vector<std::array<double, 2>> S4R::thicknessRule(const Section& sec) {
    int count; // 截面厚度积分点数
    std::vector<std::array<double, 2>> points; // 每项为 [厚度自然坐标, 积分权重]

    count = sec.integrationPointsThroughThickness();
    points.resize(static_cast<std::size_t>(count));
    if (count == 1) {
        points[0] = {0., 2.};
    } else if (sec.usesSimpsonRule()) {
        double step; // Simpson 规则在归一化厚度区间 [-1, 1] 上的等间距
        int weight; // Simpson 规则的整数权重系数，取 1、2 或 4

        step = 2. / (count - 1);
        for (int i = 0; i < count; ++i) {
            weight = i == 0 || i == count - 1 ? 1 : i % 2 == 0 ? 2 : 4;
            points[i] = {-1. + step*i, step*weight/3.};
        }
    } else {
        double x; // Legendre 多项式根的当前估计，对应厚度自然坐标
        double slope; // 多项式在当前根估计处的导数
        double p; // Legendre 递推的当前阶多项式值
        double previous; // 递推中低一阶的多项式值
        double next; // 递推得到的下一阶多项式值
        double change; // Newton 迭代的本次根修正量
        double weight; // 收敛后的高斯权重，关于厚度中心成对相同

        for (int i = 0; i < (count + 1) / 2; ++i) {
            x = std::cos(3.141592653589793 * (i + 0.75) / (count + 0.5));
            slope = 0.;
            for (int iter = 0; iter < 30; ++iter) {
                p = x;
                previous = 1.;
                for (int k = 2; k <= count; ++k) {
                    next = ((2.*k-1.)*x*p - (k-1.)*previous) / k;
                    previous = p;
                    p = next;
                }
                slope = count * (previous - x * p) / (1. - x*x);
                change = p / slope;
                x -= change;
                if (std::abs(change) < 1e-15) break;
            }
            weight = 2. / ((1. - x*x) * slope * slope);
            points[i] = {-x, weight};
            points[count - i - 1] = {x, weight};
        }
    }
    return points;
}

double S4R::sectionHeight(const MaterialPointState& point, double thickness, double offset) {
    return thickness * (.5 * point.naturalCoords()[2] - offset);
}

std::array<std::array<double, 3>, 2> S4R::layerTangents(
    const std::array<std::array<std::array<double, 3>, 2>, 2>& shell,
    double height) {
    std::array<double, 3> xi; // 指定厚度层的 ξ 切向量
    std::array<double, 3> eta; // 指定厚度层的 η 切向量

    // 对层面映射 r = r_m + height * d 求导。r_m 为中面位置，d 为厚度指向。
    xi = shell[0][0] + height * shell[1][0];
    eta = shell[0][1] + height * shell[1][1];
    return {xi, eta};
}

std::array<double, 3> S4R::surfaceLogStrain(
    const std::array<double, 3>& reference,
    const std::array<double, 3>& current) {
    double f11, f12, f22; // 面内变形梯度在参考、当前正交切向基下的上三角分量
    double b11, b22, b12; // 面内左 Cauchy-Green 张量的 11、22、12 分量
    double mean, dev, radius; // 对角项的均值、半差及两个特征值的半差
    double high, low, center, scale; // 大、小特征值及对数谱的平均项和偏量系数

    f11 = current[0] / reference[0];
    f12 = (current[1] - f11 * reference[1]) / reference[2];
    f22 = current[2] / reference[2];
    b11 = f11*f11 + f12*f12;
    b22 = f22*f22;
    b12 = f12*f22;
    mean = .5*(b11 + b22);
    dev = .5*(b11 - b22);
    radius = std::hypot(dev, b12);
    if (radius <= 1e-12 * mean) return {.5*std::log(mean), .5*std::log(mean), 0.};
    high = mean + radius;
    low = (f11*f22)*(f11*f22) / high;
    center = .25 * (std::log(high) + std::log(low));
    scale = .25 * std::log(high / low) / radius;
    return {center + scale*dev, center - scale*dev, 2.*scale*b12};
}

double S4R::planePolarAngle(const std::array<double, 3>& reference,
                            const std::array<double, 3>& current) {
    double f11, f12, f22;
    f11 = current[0] / reference[0];
    f12 = (current[1] - f11 * reference[1]) / reference[2];
    f22 = current[2] / reference[2];
    return std::atan2(-f12, f11 + f22);
}

void S4R::sectionMotion(
    const std::array<std::array<double, 3>, kNumNodes>& coords,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    const std::array<std::array<double, kNumNodes>, 2>& derivs,
    double dt,
    std::array<std::array<std::array<double, 3>, 2>, 2>& midShell,
    std::array<std::array<std::array<double, 3>, 2>, 2>& velShell,
    std::array<std::array<double, 3>, 2>& midMotion) const {
    std::array<std::array<double, 3>, kNumNodes> midCoords, midDirs; // 半步节点坐标和厚度指向
    std::array<std::array<double, 3>, kNumNodes> vel, dirRate; // 节点平动速度和厚度指向的时间导数
    std::array<double, 3> omega, halfDir, oldDir; // 节点角速度、旋转到半步和步初的指向
    const Node* nd; // 当前局部节点
    double halfDt, angle, sinc; // 半步时间、半步旋转角及其割线系数
    std::array<double, kNumNodes> weights; // 中心处的形函数值

    halfDt = .5 * dt;
    for (int a = 0; a < kNumNodes; ++a) {
        nd = node(a);
        // 步初评估使用整点速度。推进后的评估使用本增量的半步速度。
        for (int c = 0; c < Node::kNDofTrans; ++c)
            vel[a][c] = dt > 0. ? nd->dofVelHalf(c) : nd->dofVel(c);
        for (int c = 0; c < Node::kNDofRot; ++c)
            omega[c] = dt > 0. ? nd->angVelHalf(c) : nd->angVel(c);
        midCoords[a] = coords[a] - halfDt * vel[a];
        oldDir = rotate(directors[a], (-dt) * omega);
        midDirs[a] = 0.5 * (directors[a] + oldDir);
        // 与端点几何一致的弦中点和割线速度。用 sin(x)/x 避免小增量相消。
        halfDir = rotate(directors[a], (-halfDt) * omega);
        angle = halfDt * length(omega);
        sinc = angle > 0.0 ? std::sin(angle) / angle : 1.0;
        dirRate[a] = sinc * cross(omega, halfDir);
    }
    midShell = {tangentsOf(midCoords, derivs), tangentsOf(midDirs, derivs)};
    velShell = {tangentsOf(vel, derivs), tangentsOf(dirRate, derivs)};
    weights = shape(centerCoord, centerCoord);
    midMotion = {interpolate(midDirs, weights), interpolate(dirRate, weights)};
}

std::array<std::array<double, 3>, 3> S4R::layerGradient(
    const std::array<std::array<double, 3>, 3>& source,
    const std::array<std::array<double, 3>, 3>& target,
    const std::array<std::array<double, 3>, 3>& srcBasis,
    const std::array<std::array<double, 3>, 3>& dstBasis) {
    std::array<double, 3> c1, c2, c3; // 源构形的互易基乘以其体积映射行列式
    double detJ; // ξ、η、参考厚度坐标到源构形的体积映射因子
    std::array<double, 3> dir; // 沿源正交基第 j 个方向的目标导数
    std::array<std::array<double, 3>, 3> grad; // [目标分量][源方向] 的局部映射

    c1 = cross(source[1], source[2]);
    c2 = cross(source[2], source[0]);
    c3 = cross(source[0], source[1]);
    detJ = dot(c3, source[2]);
    if (!std::isfinite(detJ) || !(detJ > 1e-12 * length(c3) * length(source[2])))
        throw std::runtime_error("singular S4R layer thickness mapping");

    for (int j = 0; j < 3; ++j) {
        dir = (dot(c1, srcBasis[j]) / detJ) * target[0]
            + (dot(c2, srcBasis[j]) / detJ) * target[1]
            + (dot(c3, srcBasis[j]) / detJ) * target[2];
        for (int i = 0; i < 3; ++i) grad[i][j] = dot(dstBasis[i], dir);
    }
    return grad;
}

double S4R::deformedPointThickness(
    const MaterialPointState& point,
    const Material& material,
    const std::array<double, 3>& stress,
    double thickness) {
    double strain; // 派生材料由当前应力及积分点状态恢复的厚度对数应变
    double dz; // 该积分点加权后的当前层厚贡献

    strain = material.thicknessLogStrain(stress, point);
    dz = .5 * thickness * point.weight() * std::exp(strain);
    if (!(dz > 0.) || !std::isfinite(dz) || !std::isfinite(length(stress)))
        throw std::runtime_error("non-finite shell section response");
    return dz;
}

void S4R::addSectionPointLoads(
    const std::array<double, 3>& stress,
    const std::array<std::array<double, kNumNodes>, 2>& gradient,
    const std::array<std::array<double, 3>, 3>& basis,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    double volume,
    double height,
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& loads) {
    double fx, fy; // 应力与形函数梯度收缩后，在两条正交切向上的分量
    std::array<double, 3> force, moment; // 此积分点对当前节点的空间力和关于参考面的力矩

    for (int a = 0; a < kNumNodes; ++a) {
        fx = stress[0]*gradient[0][a] + stress[2]*gradient[1][a];
        fy = stress[2]*gradient[0][a] + stress[1]*gradient[1][a];
        force = volume * (fx * basis[0] + fy * basis[1]);
        // 由积分点到参考面的厚度力臂和节点厚度指向计算力矩。
        moment = height * cross(directors[a], force);
        loads[0][a] = loads[0][a] + force;
        loads[1][a] = loads[1][a] + moment;
    }
}

double S4R::integrateSection(
    const Material& material,
    const std::array<std::array<std::array<double, 3>, 2>, 2>& reference,
    const std::array<std::array<double, 3>, kNumNodes>& current,
    const std::array<double, 3>& normal,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    const std::array<std::array<double, 3>, 2>& secDirs,
    double referenceThickness,
    MaterialPointKinematics& kin,
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& loads,
    std::vector<std::unique_ptr<MaterialPointState>>& trials) const {
    double offset; // 截面参考面相对中面的偏置，以壳厚为单位
    double curThick; // 当前构形中各厚度积分点的厚度贡献之和
    std::array<std::array<double, kNumNodes>, 2> derivs, gradient; // 形函数的自然导数和当前切向导数
    double height; // 积分点相对参考面的厚度坐标
    double dz, detJ, volume; // 当前厚度贡献、层面面积映射行列式和积分体积
    std::array<std::array<std::array<double, 3>, 2>, 2> curShell; // 步末中面和指向场的自然导数
    std::array<std::array<std::array<double, 3>, 2>, 2> midShell, velShell; // 半步壳面映射和速度场的自然导数
    std::array<std::array<double, 3>, 2> midMotion; // 半步中心指向和指向变化率，供厚度方向求导
    std::array<std::array<double, 3>, 2> tangents, refTan; // 当前和参考层面的 ξ、η 切向量
    std::array<std::array<double, 3>, 2> midTan, oldTan, velDerivs; // 半步和步初切向量、层面速度导数
    std::array<std::array<double, 3>, 3> basis, refBasis; // 当前和参考层面的正交切向基及单位法向
    std::array<std::array<double, 3>, 3> midBasis; // 半步层面的正交切向基及单位法向
    std::array<double, 3> jacobian, refJac; // 当前和参考层面映射的三个上三角分量
    double endAngle, midAngle, oldAngle; // 各时刻极分解旋转在相应层面基中的角度
    std::array<double, 3> stress; // 当前切向基下的平面应力

    offset = section()->offset();
    derivs = naturalGradients();
    curShell = {tangentsOf(current, derivs), tangentsOf(directors, derivs)};
    sectionMotion(current, directors, derivs, kin.dt, midShell, velShell, midMotion);
    if (kin.dt > 0.0) trials.reserve(integrationPoints().size());
    curThick = 0.;
    // point 对应当前厚度积分点，并持有该点的应力和材料历史。
    for (MaterialPointState* point : integrationPoints()) {
        height = sectionHeight(*point, referenceThickness, offset);
        tangents = layerTangents(curShell, height);
        basis = tangentBasis(tangents);
        if (dot(basis[2], normal) <= 0.)
            throw std::runtime_error("shell thickness layer inverted relative to its midsurface");

        refTan = layerTangents(reference, height);
        refBasis = tangentBasis(refTan);
        refJac = tangentJacobian(refTan, refBasis);
        jacobian = tangentJacobian(tangents, basis);
        kin.strain = surfaceLogStrain(refJac, jacobian);
        kin.deformationGradient = layerGradient(
            {refTan[0], refTan[1], secDirs[0]},
            {tangents[0], tangents[1], secDirs[1]}, refBasis, basis);

        midTan = layerTangents(midShell, height);
        velDerivs = layerTangents(velShell, height);
        midBasis = tangentBasis(midTan);
        kin.velocityGradient = layerGradient(
            {midTan[0], midTan[1], midMotion[0]},
            {velDerivs[0], velDerivs[1], midMotion[1]}, midBasis, midBasis);
        // 层速度 v = v_m + height * d_dot，将膜、弯曲和横向剪切率送入本构。
        kin.strainRate = {kin.velocityGradient[0][0],
                          kin.velocityGradient[1][1],
                          kin.velocityGradient[2][2],
                          kin.velocityGradient[0][1] + kin.velocityGradient[1][0],
                          kin.velocityGradient[0][2] + kin.velocityGradient[2][0],
                          kin.velocityGradient[1][2] + kin.velocityGradient[2][1]};
        // 对称速度梯度在半步积分。切向分量随对应的局部基输运到步末。
        for (std::size_t c = 0; c < kin.strainRate.size(); ++c)
            kin.strainIncrement[c] = kin.dt * kin.strainRate[c];

        MaterialPointState* state = point;
        if (kin.dt > 0.0) {
            for (int i = 0; i < 2; ++i) oldTan[i] = midTan[i] - (0.5*kin.dt) * velDerivs[i];
            endAngle = planePolarAngle(refJac, jacobian);
            midAngle = planePolarAngle(refJac, tangentJacobian(midTan, midBasis));
            oldAngle = planePolarAngle(refJac, tangentJacobian(oldTan, tangentBasis(oldTan)));
            // Green–Naghdi：取总极分解旋转之差，并在两个随层面的切向基之间传输。
            kin.planeRot = endAngle - oldAngle;
            kin.midPlaneRot = endAngle - midAngle;
            trials.push_back(point->makeTrial());
            state = trials.back().get();
        }
        stress = material.updateMatPoint(kin, *state);
        dz = deformedPointThickness(*state, material, stress, referenceThickness);
        detJ = jacobian[0] * jacobian[2];
        volume = reducedGaussWeight() * detJ * dz;
        gradient = cartesianGradients(derivs, jacobian);
        addSectionPointLoads(stress, gradient, basis, directors, volume, height, loads);

        curThick += dz;
        state->setDetJ(detJ);
    }
    return curThick;
}

double S4R::shearModulus(const Material& material) {
    return material.young() / (2. * (1. + material.poisson()));
}

std::array<double, 2> S4R::shearAtCenter(
    const std::array<std::array<double, 3>, kNumNodes>& coordinates,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    const std::array<double, 3>& jacobian) const {
    std::array<double, 2> covariant; // 由边插值得到的 ξ、η 协变横向剪切分量
    int a, b; // 当前边的两个局部节点下标
    std::array<double, 3> side, dirSum; // 有向边矢量及两端厚度指向的和
    double gx, gy; // 换算到两条正交切向基后的横向剪切分量

    covariant = {};
    for (int edge = 0; edge < 4; ++edge) {
        a = sidePairs[edge][0];
        b = sidePairs[edge][1];
        side = coordinates[b] - coordinates[a];
        dirSum = directors[a] + directors[b];
        covariant[edge / 2] += .125 * dot(side, dirSum);
    }
    gx = covariant[0] / jacobian[0];
    gy = (covariant[1] - jacobian[1] * gx) / jacobian[2];
    return {gx, gy};
}

std::array<std::array<std::array<double, 3>, S4R::kNumNodes>, 2> S4R::transverseShearLoads(
    const std::array<std::array<double, 3>, kNumNodes>& coordinates,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    const std::array<double, 3>& jacobian,
    const std::array<double, 2>& shear,
    double stiffness) const {
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> loads; // 横向剪切产生的节点力和力矩
    double eta; // 与 η 协变剪切分量功共轭的量
    double coeff; // 当前边的剪切贡献系数
    std::array<double, 2> flux; // 与 ξ、η 协变剪切分量功共轭的两项
    int a, b; // 当前边的两个局部节点下标
    std::array<double, 3> derivative, side; // 两端成对施加的剪切力、有向边矢量


    eta = stiffness * shear[1] / jacobian[2];
    flux = {(stiffness * shear[0] - jacobian[1] * eta) / jacobian[0], eta};
    loads = {};
    for (int edge = 0; edge < 4; ++edge) {
        a = sidePairs[edge][0];
        b = sidePairs[edge][1];
        coeff = .125 * flux[edge / 2];
        derivative = coeff * (directors[a] + directors[b]);
        side = coordinates[b] - coordinates[a];
        loads[0][a] = loads[0][a] - derivative;
        loads[0][b] = loads[0][b] + derivative;
        loads[1][a] = loads[1][a] + coeff * cross(directors[a], side);
        loads[1][b] = loads[1][b] + coeff * cross(directors[b], side);
    }
    return loads;
}

std::array<std::array<std::array<double, 3>, S4R::kNumNodes>, 2> S4R::hourglassLoads(
    const std::array<std::array<double, 3>, kNumNodes>& reference,
    const std::array<std::array<double, 3>, kNumNodes>& current,
    const std::array<std::array<double, 3>, kNumNodes>& refDirs,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    const std::array<std::array<double, 3>, 3>& referenceBasis,
    const std::array<std::array<double, 3>, 3>& currentBasis,
    const std::array<std::array<double, kNumNodes>, 2>& referenceGradient,
    double scale,
    double area,
    double thickness) const {
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> loads; // 沙漏控制产生的节点力和力矩
    std::array<double, kNumNodes> mode; // 节点交替模态的权重，随后剔除仿射运动部分
    std::array<double, 3> affine; // 用初始交替权重求得的参考节点坐标加权和
    std::array<double, 3> initial, initDir; // 参考构形的位置及厚度指向模态
    std::array<double, 3> residual; // 扣除共转参考模态后的当前构形残量
    std::array<double, 3> normal; // 模态残量在当前壳面法向上的投影
    std::array<double, 3> force; // 按模态权重分给各节点的稳定化力矢量
    std::array<double, 3> dirMode; // 扣除共转参考模态后的厚度指向残量
    double affineX, affineY; // 仿射加权和在两条参考正交切向上的投影
    double span, k, bendK; // 单元面积平方根、平动沙漏刚度和转动沙漏刚度

    if (!hourglassControl()) return {};

    // Remove affine motion before penalizing the alternating nodal mode.
    mode = {1., -1., 1., -1.};
    affine = interpolate(reference, mode);
    affineX = dot(affine, referenceBasis[0]);
    affineY = dot(affine, referenceBasis[1]);
    for (int a = 0; a < kNumNodes; ++a)
        mode[a] -= affineX*referenceGradient[0][a] + affineY*referenceGradient[1][a];

    initial = interpolate(reference, mode);
    initDir = interpolate(refDirs, mode);
    residual = interpolate(current, mode);
    dirMode = interpolate(directors, mode);
    // 初始翘曲可带有非零参考模态。将它们输运到当前基后再扣除，保持刚体零响应。
    for (int c = 0; c < 3; ++c) {
        residual = residual - dot(initial, referenceBasis[c]) * currentBasis[c];
        dirMode = dirMode - dot(initDir, referenceBasis[c]) * currentBasis[c];
    }
    normal = dot(residual, currentBasis[2])*currentBasis[2];
    span = std::sqrt(area);
    k = .05 * scale / (span * span);
    force = k*(residual - normal) + (k * thickness*thickness / (span*span))*normal;
    bendK = k * thickness*thickness / 12.;
    for (int a = 0; a < kNumNodes; ++a) {
        loads[0][a] = mode[a]*force;
        loads[1][a] = (mode[a] * bendK) * cross(directors[a], dirMode);
    }
    return loads;
}

std::array<std::array<std::array<double, 3>, S4R::kNumNodes>, 2> S4R::drillingLoads(
    const std::array<std::array<double, 3>, kNumNodes>& rotations,
    const std::array<std::array<double, 3>, 3>& referenceBasis,
    const std::array<std::array<double, 3>, 3>& currentBasis,
    const std::array<std::array<double, kNumNodes>, 2>& currentGradient,
    double scale) {
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> loads; // 绕法向转动稳定化产生的节点力和力矩
    double sumMoment; // 所有节点绕法向的稳定化力矩标量之和
    double angle, moment; // 当前节点的有符号绕法向转角及对应力矩
    std::array<double, 3> axis; // 参考第一切向基随当前节点转动后的方向

    sumMoment = 0.;
    for (int a = 0; a < kNumNodes; ++a) {
        axis = rotate(referenceBasis[0], rotations[a]);
        angle = std::atan2(dot(axis, currentBasis[1]), dot(axis, currentBasis[0]));
        moment = .001 * scale * angle;
        loads[1][a] = moment * currentBasis[2];
        sumMoment += moment;
    }
    for (int a = 0; a < kNumNodes; ++a)
        loads[0][a] = -(sumMoment * currentGradient[0][a]) * currentBasis[1];
    return loads;
}

void S4R::assembleNodalLoads(
    const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& section,
    const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& shear,
    const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& hourglass,
    const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& drilling) const {
    std::array<double, 3> force, moment; // 当前节点汇总后的空间内力和内力矩
    Node* n; // 将要写入力和力矩的单元节点

    for (int a = 0; a < kNumNodes; ++a) {
        force = section[0][a] + shear[0][a] + hourglass[0][a] + drilling[0][a];
        moment = section[1][a] + shear[1][a] + hourglass[1][a] + drilling[1][a];
        n = node(a);
        for (int c = 0; c < Node::kNDofTrans; ++c) { // c 为空间分量下标
            n->addIntForce(c, force[c]);
            n->addIntForce(c + Node::kNDofTrans, moment[c]);
        }
    }
}

void S4R::initializeIntegrationPoints(const Material& mat) {
    const Section* sec; // 已绑定的截面，通过虚接口查询厚度积分配置
    std::vector<std::array<double, 2>> rule; // 各厚度积分点的 [自然坐标, 权重]
    std::array<std::array<double, 3>, kNumNodes> coords, directors; // 参考节点坐标和厚度指向
    std::array<std::array<double, kNumNodes>, 2> derivs; // 中面中心的形函数自然导数
    std::array<std::array<double, 3>, 2> midsurface, dirTan, tangents; // 中面、指向场和积分层的 ξ、η 切向量
    std::array<std::array<std::array<double, 3>, 2>, 2> reference; // 参考中面切向量和指向场自然导数
    double thickness, offset, height; // 参考壳厚、偏置厚度比、积分点距参考面的有符号距离
    MaterialPointState* point; // 由派生材料创建的当前厚度积分点状态
    std::array<std::array<double, 3>, 3> basis; // 积分层的两条单位切向基及单位法向
    std::array<double, 3> jacobian; // 参考积分层的上三角切向映射

    sec = section();
    if (!reducedIntegration() || !sec || sec->integrationPointsThroughThickness() <= 0 || sec->composite()) {
        ShellElement::initializeIntegrationPoints(mat);
        return;
    }
    rule = thicknessRule(*sec);
    coords = referenceCoordinates();
    directors = referenceDirectors(coords);
    derivs = naturalGradients();
    midsurface = tangentsOf(coords, derivs);
    dirTan = tangentsOf(directors, derivs);
    reference = {midsurface, dirTan};
    thickness = sectionThickness();
    offset = sec->offset();
    // 分配过程中通过 Material::createPointState() 调用实际派生材料的工厂。
    allocateIntegrationPoints(mat, rule.size());
    for (std::size_t g = 0; g < rule.size(); ++g) { // g 为厚度积分点下标
        point = integrationPoints()[g];
        point->setNaturalCoords(centerCoord, centerCoord, rule[g][0]);
        point->setWeight(rule[g][1]);
        height = sectionHeight(*point, thickness, offset);
        tangents = layerTangents(reference, height);
        basis = tangentBasis(tangents);
        jacobian = tangentJacobian(tangents, basis);
        point->setDetJ(jacobian[0] * jacobian[2]);
    }
}

void S4R::getExtForce(const DistributedLoad& load, const std::string& face,
                      double magnitude, bool nlgeom) const {
    std::array<std::array<double, 3>, kNumNodes> coords, forces{}; // 壳中面坐标和一致节点力
    std::array<std::array<double, kNumNodes>, 2> derivs; // 形函数沿 ξ、η 的导数
    std::array<std::array<double, 3>, 2> tangents; // 压力积分点的两条中面切向量
    std::array<double, kNumNodes> weights; // 压力积分点的形函数值
    std::array<double, 3> areaVec, traction; // 有向面积向量和乘过面积 Jacobian 的压力
    double pressure, jac; // 相对正法向的压力和面积 Jacobian

    if (!load.surface() || load.label() != "P") {
        throw std::runtime_error("S4R supports DSLOAD surface pressure P");
    }
    if (face != "SPOS" && face != "SNEG") {
        throw std::runtime_error("invalid shell pressure face '" + face + "'");
    }
    if (!topologyBound() || !std::isfinite(magnitude)) {
        throw std::runtime_error("shell pressure requires bound nodes and a finite magnitude");
    }

    coords = referenceCoordinates();
    if (nlgeom) coords = currentCoordinates(coords);
    // 正压力指向受载面的内侧，SPOS 与中面正法向相反。
    pressure = face == "SPOS" ? -magnitude : magnitude;
    // 积分 N_a p (∂x/∂ξ × ∂x/∂η)，用当前构形实现随动压力。
    for (const auto& point : surfaceRule()) {
        derivs = naturalGradients(point[0], point[1]);
        tangents = tangentsOf(coords, derivs);
        areaVec = cross(tangents[0], tangents[1]);
        jac = length(areaVec);
        if (!(jac > 0.) || !std::isfinite(jac)) {
            throw std::runtime_error("degenerate shell pressure surface");
        }
        traction = (pressure * point[2]) * areaVec;
        weights = shape(point[0], point[1]);
        for (int a = 0; a < kNumNodes; ++a) {
            forces[a] = forces[a] + weights[a] * traction;
        }
    }
    for (int a = 0; a < kNumNodes; ++a) {
        for (int i = 0; i < Node::kNDofTrans; ++i) {
            node(a)->addExtForce(i, forces[a][i]);
        }
    }
}

void S4R::ComputeMass() const {
    const Material* mat; // 截面绑定的材料基类指针，仍指向实际的派生材料
    const ElementDofLayout* layout; // 单元局部节点和自由度分量的排列
    std::vector<double> mass; // 与布局同序的节点平动质量及转动惯量

    layout = &massInputs(mat);
    try {
        // 按当前单元的面内规则积分质量与转动惯量，再按自由度布局累加。
        mass = explicitMass(*layout, mat);
        addNodalMass(*layout, mass);
    } catch (const std::exception& error) {
        failMass(error.what());
    }
}

double S4R::rotaryInertiaScale(const std::array<std::array<double, 3>, 2>& refTan,
                              double thickness) const {
    double span; // 用参考中面中心切向量计算的特征长度
    double ratio; // 参考中面特征长度与壳厚之比
    double term; // Abaqus/Explicit 有限应变壳公式中的 3ε(L/h)²

    if (type() != "S4R") return 1.0;
    span = 2.0 * length(cross(refTan[0], refTan[1])) /
           std::max(length(refTan[0]), length(refTan[1]));
    ratio = span / thickness;
    term = 0.75 * ratio * ratio; // 默认 ε = 1/4
    return std::sqrt(std::hypot(4.0, term * term));
}

std::vector<double> S4R::explicitMass(const ElementDofLayout& layout, const Material* material) const {
    double density, offset; // 材料密度、截面参考面偏置与厚度之比
    double thickness, measure; // 积分点的参考壳厚及该点的质量积分测度
    double rotScale; // 节点转动惯量的统一倍率
    std::array<std::array<double, 3>, kNumNodes> reference; // 各节点的参考构形空间坐标
    std::array<double, kNumNodes> mass; // 逐节点累加的集中平动质量
    std::array<double, kNumNodes> inertia; // 逐节点累加的集中转动惯量
    std::array<double, kNumNodes> shapeVals; // 当前面内积分点的节点形函数值
    std::array<std::array<double, kNumNodes>, 2> derivs; // 各形函数对 ξ、η 的偏导数
    std::array<std::array<double, 3>, 2> tangents; // 参考壳面的 ξ、η 两条切向量，各有 3 个空间分量
    std::array<double, 3> areaVector; // 两条切向量的叉积，模长为面积映射的积分因子
    std::vector<double> result; // 按 layout.entries 的顺序存放质量与惯量

    density = shellMaterial(material).density();
    reference = referenceCoordinates();
    offset = section()->offset();
    derivs = naturalGradients();
    tangents = tangentsOf(reference, derivs);
    rotScale = rotaryInertiaScale(tangents, sectionThickness());
    mass = {};
    inertia = {};
    // 选用与面内拓扑匹配的积分点和权重。
    for (const auto& point : surfaceRule()) {
        derivs = naturalGradients(point[0], point[1]);
        tangents = tangentsOf(reference, derivs);
        areaVector = cross(tangents[0], tangents[1]);
        thickness = thicknessAt(point[0], point[1]);
        measure = density * length(areaVector) * thickness * point[2];
        shapeVals = shape(point[0], point[1]);
        for (int a = 0; a < kNumNodes; ++a) {
            mass[a] += measure * shapeVals[a];
            inertia[a] += measure * shapeVals[a] * thickness*thickness * (1./12. + offset*offset);
        }
    }
    result.reserve(layout.entries.size());
    for (const ElementDofEntry& entry : layout.entries) {
        if (entry.component < Node::kNDofTrans) {
            result.push_back(mass[entry.nodeIndex]);
        } else {
            result.push_back(rotScale * inertia[entry.nodeIndex]);
        }
    }
    return result;
}

std::optional<std::array<std::array<double, 3>, 3>> S4R::globalStress(int point) const {
    const MaterialPointState* state; // 本厚度积分点保存的局部平面应力
    std::array<std::array<double, 3>, 2> basis; // 当前积分层的两条正交切向基
    std::array<std::array<double, 3>, 3> stress; // 整体坐标下的对称应力张量
    double s11, s22, s12; // 两个法向分量和一个切向剪应力

    state = point < 0 ? nullptr : integrationPoint(point);
    if (!state) return std::nullopt;
    basis = stressBasis(point);
    s11 = state->stress(0);
    s22 = state->stress(1);
    s12 = state->stress(2);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            stress[i][j] = s11 * basis[0][i] * basis[0][j] + s22 * basis[1][i] * basis[1][j] +
                           s12 * (basis[0][i] * basis[1][j] + basis[1][i] * basis[0][j]);
        }
    }
    return stress;
}

std::array<std::array<double, 3>, 2> S4R::stressBasis(int sectionPoint) const {
    const MaterialPointState* point; // sectionPoint 指定的厚度积分点状态
    std::array<std::array<double, 3>, kNumNodes> reference, coords; // 节点参考坐标和当前坐标
    std::array<std::array<double, 3>, kNumNodes> rotations; // 各节点当前转动向量
    std::array<std::array<double, 3>, kNumNodes> refDirs, directors; // 节点参考厚度指向和当前厚度指向
    std::array<std::array<double, kNumNodes>, 2> derivs; // 中面中心的形函数自然导数
    std::array<std::array<double, 3>, 2> midsurface, dirTan, tangents; // 中面、指向场和目标层的 ξ、η 切向量
    std::array<std::array<std::array<double, 3>, 2>, 2> current; // 当前中面切向量与指向场自然导数组合
    const Section* sec; // 截面基类指针，用于读取参考面偏置
    double thickness, height; // 参考壳厚和目标积分层距参考面的有符号距离
    std::array<std::array<double, 3>, 3> basis; // 目标层的两条单位切向基和单位法向

    point = sectionPoint < 0 ? nullptr : integrationPoint(sectionPoint);
    if (!point) throw std::out_of_range("S4R section point is out of range");
    reference = referenceCoordinates();
    coords = currentCoordinates(reference);
    rotations = nodalRotations();
    refDirs = referenceDirectors(reference);
    directors = currentDirectors(refDirs, rotations);
    derivs = naturalGradients();
    midsurface = tangentsOf(coords, derivs);
    dirTan = tangentsOf(directors, derivs);
    current = {midsurface, dirTan};
    sec = section();
    if (!sec || sec->integrationPointsThroughThickness() <= 0)
        throw std::runtime_error("S4R stress basis requires a shell section");
    thickness = sectionThickness();
    height = sectionHeight(*point, thickness, sec->offset());
    tangents = layerTangents(current, height);
    basis = tangentBasis(tangents);
    return {basis[0], basis[1]};
}

double S4R::rotaryVisc(const Step& step, const TimeControl& clock, const Material& material,
                      std::array<std::array<double, 6>, kNumNodes>& mode) const {
    const BulkViscosity* visc; // 步级体黏性参数，壳的弯曲阻尼只使用线性系数
    std::array<std::array<double, 3>, kNumNodes> ref, coords, dirs; // 参考坐标、半步坐标和指向
    std::array<std::array<double, kNumNodes>, 2> derivs, grad; // 自然导数与局部正交导数
    std::array<std::array<double, 3>, 2> refTan, tangents, dirTan; // 壳面和指向的两条切向导数
    std::array<std::array<double, 3>, 3> basis; // 半步壳面正交基
    std::array<double, 3> jac, vel, omega, trans, rot; // 面映射、速度和曲率率算子的平动与转动部分
    double halfDt, refJac, area, span, h0, h, density, speed, nu; // 时间、几何和波速参数

    visc = step.bulkViscosity();
    if (!visc || visc->linear() == 0.0) return 0.0;

    ref = referenceCoordinates();
    coords = currentCoordinates(ref);
    dirs = currentDirectors(referenceDirectors(ref), nodalRotations());
    halfDt = clock.halfDt();
    if (halfDt > 0.0) {
        for (int a = 0; a < kNumNodes; ++a) {
            for (int c = 0; c < 3; ++c) {
                vel[c] = node(a)->dofVelHalf(c);
                omega[c] = node(a)->angVelHalf(c);
            }
            coords[a] = coords[a] - halfDt * vel;
            dirs[a] = rotate(dirs[a], (-halfDt) * omega);
        }
    }

    derivs = naturalGradients();
    refTan = tangentsOf(ref, derivs);
    refJac = length(cross(refTan[0], refTan[1]));
        span = 2.0 * refJac / std::max(length(refTan[0]), length(refTan[1]));
    tangents = tangentsOf(coords, derivs);
    basis = tangentBasis(tangents);
    jac = tangentJacobian(tangents, basis);
    area = reducedGaussWeight() * jac[0] * jac[2];
    grad = cartesianGradients(derivs, jac);
    dirTan = tangentsOf(dirs, grad);

    // 曲率迹 g^(ij) (x_,i · d_,j) 的变分。平动项包含逆度量的变分，刚体运动下曲率率为零。
    for (int a = 0; a < kNumNodes; ++a) {
        trans = {};
        rot = {};
        for (int i = 0; i < 2; ++i) {
            trans = trans + grad[i][a] * dirTan[i];
            rot = rot + grad[i][a] * basis[i];
            for (int j = 0; j < 2; ++j)
                trans = trans - (grad[i][a] * (dot(basis[i], dirTan[j]) +
                                               dot(basis[j], dirTan[i]))) * basis[j];
        }
        rot = cross(dirs[a], rot);
        mode[a] = {trans[0], trans[1], trans[2], rot[0], rot[1], rot[2]};
    }

    h0 = sectionThickness();
    h = 0.0;
    // 阻尼力和步长共用已提交的厚度，避免因试算状态不同得到两套阻尼算子。
    for (const MaterialPointState* point : integrationPoints()) {
        const std::array<double, 3> stress{point->stress(0), point->stress(1), point->stress(2)};
        h += deformedPointThickness(*point, material, stress, h0);
    }
    density = material.density() * reducedGaussWeight() * refJac * h0 / (area * h);
    nu = material.poisson();
    speed = std::sqrt(material.young() * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu) * density));
    return area * visc->linear() * (h0 * h0 / 12.0) * density * speed * span * h;
}

void S4R::addRotaryDamping(const Step& step, const TimeControl& clock, const Material& material) const {
    std::array<std::array<double, 6>, kNumNodes> mode; // 曲率率对节点平动和转动速度的权重
    double visc, rate, moment; // 阻尼系数、曲率迹变化率和乘过面积的黏性弯矩

    visc = rotaryVisc(step, clock, material, mode);
    if (visc == 0.0) return;
    rate = 0.0;
    for (int a = 0; a < kNumNodes; ++a) {
        for (int c = 0; c < Node::kNDof; ++c) {
            const double vel = clock.usedDt() > 0.0 ? node(a)->dofVelHalf(c) : node(a)->dofVel(c);
            rate += mode[a][c] * vel;
        }
    }
    moment = visc * rate;
    for (int a = 0; a < kNumNodes; ++a) {
        for (int c = 0; c < Node::kNDof; ++c)
            node(a)->addDampForce(c, mode[a][c] * moment);
    }
}

double S4R::viscousStableStep(double baseDt, const Step& step, const TimeControl& clock) const {
    const Material* mat; // 质量和旋转黏性使用的截面材料
    const ElementDofLayout* layout; // 单元平动和转动自由度排列
    std::array<std::array<double, 6>, kNumNodes> mode; // 与阻尼装配相同的曲率率算子
    std::vector<double> mass; // 单元集中质量和转动惯量
    double visc, bound, ratio; // 原步长、黏性系数、阻尼模态特征值及阻尼比

    layout = &massInputs(mat);
    visc = rotaryVisc(step, clock, *mat, mode);
    if (visc == 0.0) return baseDt;

    mass = explicitMass(*layout, mat);
    bound = 0.0;
    const std::size_t count = layout->entries.size();
    for (std::size_t i = 0; i < count; ++i) {
        const auto& entry = layout->entries[i];
        const double value = mode[entry.nodeIndex][entry.component];
        bound += value * value / mass[i];
    }
    // 单点积分的黏性矩阵为 ηA BᵀB，质量归一化后唯一非零特征值为 ηA B M⁻¹ Bᵀ。
    ratio = 0.25 * baseDt * visc * bound;
    return baseDt / (std::hypot(1.0, ratio) + ratio);
}

double S4R::getTimeInc() const {
    const Section* shell; // 单元绑定的截面基类指针
    const Material* secMat; // 截面提供的材料基类指针
    const Material* material; // 能力和参数检查后的材料
    std::array<std::array<double, 3>, kNumNodes> reference, coords; // 节点参考坐标和当前坐标
    std::array<std::array<double, kNumNodes>, 2> derivs; // 中面中心的形函数自然导数
    std::array<std::array<double, 3>, 2> curTan, refTan; // 当前和参考中面的 ξ、η 切向量
    std::array<std::array<double, 3>, 3> curBasis, refBasis; // 当前和参考中面的正交切向与法向
    std::array<double, 3> curJac, refJac; // 当前和参考中面映射的上三角分量
    double edge, span; // 当前最长边及用中面面积除以该边得到的特征长度
    double nu, speed; // 材料泊松比及用于显式稳定性估计的膨胀波速
    double curDetJ, refDetJ; // 两个构形的中面面积映射行列式
    double areaRatio, thickness; // 当前与参考构形的面积比、参考厚度
    double rotLen; // 转动惯量缩放后，原厚度限值对应的等效长度

    shell = section();
    secMat = shell ? shell->material() : nullptr;
    material = &shellMaterial(secMat);
    reference = referenceCoordinates();
    coords = currentCoordinates(reference);
    derivs = naturalGradients();
    curTan = tangentsOf(coords, derivs);
    refTan = tangentsOf(reference, derivs);
    curBasis = tangentBasis(curTan);
    refBasis = tangentBasis(refTan);
    curJac = tangentJacobian(curTan, curBasis);
    refJac = tangentJacobian(refTan, refBasis);
    edge = 0.;
    for (int a = 0; a < kNumNodes; ++a) {
        edge = std::max(edge, length(coords[(a + 1) % kNumNodes] - coords[a]));
    }
    span = reducedGaussWeight() * curJac[0] * curJac[2] / edge;
    nu = material->poisson();
    speed = std::sqrt(material->young() * (1. - nu)
                      / ((1. + nu) * (1. - 2. * nu) * material->density()));
    curDetJ = curJac[0] * curJac[2];
    refDetJ = refJac[0] * refJac[2];
    areaRatio = curDetJ / refDetJ;
    thickness = sectionThickness();
    // I 放大 R 倍时，转动主导模态的频率估计按 1/√R 降低。面内上限仍由当前几何决定。
    rotLen = thickness * std::sqrt(rotaryInertiaScale(refTan, thickness)) / std::max(1., areaRatio);
    return .5 * std::min(span, rotLen) / speed;
}


S4R::S4R(int id, const std::vector<int>& nodeIds, std::string type, bool reduced)
    : ShellElement(id, std::move(type), nodeIds, 9, reduced ? kNumGaussReduced : kNumGaussFull, reduced) {
    if (nodeIds.size() != kNumNodes) throw std::invalid_argument("S4R requires four nodes");
}


double S4R::getTimeInc(const Step& step, const TimeControl& clock) const {
    const double baseDt = getTimeInc();
    return viscousStableStep(baseDt, step, clock);
}

void S4R::getIntForce(const Step& step, TimeControl* clock) const {
    const Section* shell; // 单元绑定的截面基类指针
    const Material* secMat; // 截面提供的材料基类指针
    const Material* material; // 经校验的材料，计算时调用实际派生类的虚函数
    double refThick, curThick; // 参考厚度和厚度方向积分后的当前厚度
    std::array<std::array<double, 3>, kNumNodes> reference, current; // 节点参考坐标和当前坐标
    std::array<std::array<double, 3>, kNumNodes> rotations; // 当前节点转动向量
    std::array<std::array<double, 3>, kNumNodes> refDirs, directors; // 参考和当前的节点厚度指向
    std::array<double, kNumNodes> shapeVals; // 中心处的形函数值，用于插值厚度指向
    std::array<std::array<double, 3>, 2> secDirs; // 参考和步末的中心指向，即厚度方向的几何偏导
    std::array<std::array<double, kNumNodes>, 2> derivs; // 中面中心的形函数自然导数
    std::array<std::array<double, kNumNodes>, 2> refGrad, curGrad; // 参考和当前切向基下的形函数导数
    std::array<std::array<double, 3>, 2> refTan, curTan; // 参考和当前中面的 ξ、η 切向量
    std::array<std::array<double, 3>, 2> refDirTan; // 参考厚度指向场的 ξ、η 导数
    std::array<std::array<double, 3>, 3> refBasis, curBasis; // 两个构形的正交切向与单位法向
    std::array<double, 3> refJac, curJac; // 两个构形的中面上三角切向映射
    std::array<std::array<std::array<double, 3>, 2>, 2> refShell; // 参考中面切向量和指向场自然导数
    MaterialPointKinematics kin; // 逐层传给材料的运动学及时间
    double detJ, area; // 当前面积映射行列式和中面缩减积分面积
    double shear, shearK, stabScale; // 剪切模量、横向剪切刚度和稳定化刚度尺度
    std::array<double, 2> refShear, curShear, shearStr; // 参考剪切量、当前剪切量和两者的差
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> secLoads, shearLoads; // 截面和横向剪切载荷
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> hourglass, drilling; // 两种稳定化载荷
    std::vector<std::unique_ptr<MaterialPointState>> trials; // 截面试算点，待单元载荷装配后提交

    validateForceInputs(step, clock);

    shell = section();
    secMat = shell ? shell->material() : nullptr;
    material = &shellMaterial(secMat);
    refThick = sectionThickness();

    reference = referenceCoordinates();
    current = currentCoordinates(reference);
    rotations = nodalRotations();
    derivs = naturalGradients();
    refTan = tangentsOf(reference, derivs);
    curTan = tangentsOf(current, derivs);
    refBasis = tangentBasis(refTan);
    curBasis = tangentBasis(curTan);
    refJac = tangentJacobian(refTan, refBasis);
    curJac = tangentJacobian(curTan, curBasis);
    refDirs = referenceDirectors(reference);
    directors = currentDirectors(refDirs, rotations);
    const auto center = reducedGaussPoint();
    shapeVals = shape(center[0], center[1]);
    secDirs = {interpolate(refDirs, shapeVals), interpolate(directors, shapeVals)};
    validateDirectorOrientation(secDirs[1], curBasis[2]);

    refDirTan = tangentsOf(refDirs, derivs);
    refShell = {refTan, refDirTan};
    kin.dt = clock->usedDt();
    kin.stepTime = clock->currentTime();
    kin.totalTime = clock->analysisTime();
    kin.nlgeom = step.nlgeom();
    secLoads = {};
    curThick = integrateSection(*material, refShell, current, curBasis[2],
                                directors, secDirs, refThick, kin, secLoads, trials);

    detJ = curJac[0] * curJac[2];
    area = reducedGaussWeight() * detJ;
    shear = shearModulus(*material);
    refShear = shearAtCenter(reference, refDirs, refJac);
    curShear = shearAtCenter(current, directors, curJac);
    shearStr = {curShear[0] - refShear[0], curShear[1] - refShear[1]};
    shearK = (5./6.) * shear * curThick * area;
    shearLoads = transverseShearLoads(current, directors, curJac, shearStr, shearK);

    refGrad = cartesianGradients(derivs, refJac);
    curGrad = cartesianGradients(derivs, curJac);
    stabScale = shear * curThick * area;
    hourglass = {};
    if (hourglassControl()) {
        hourglass = hourglassLoads(reference, current, refDirs, directors, refBasis, curBasis,
                                   refGrad, stabScale, area, curThick);
    }
    drilling = drillingLoads(rotations, refBasis, curBasis, curGrad, stabScale);

    assembleNodalLoads(secLoads, shearLoads, hourglass, drilling);
    addRotaryDamping(step, *clock, *material);
    for (std::size_t i = 0; i < trials.size(); ++i)
        integrationPoints()[i]->commitTrial(*trials[i]);
}

std::array<double, 4> S4R::shape(double xi, double eta) {
    return {0.25*(1.-xi)*(1.-eta), 0.25*(1.+xi)*(1.-eta),
            0.25*(1.+xi)*(1.+eta), 0.25*(1.-xi)*(1.+eta)};
}

std::array<std::array<double, 4>, 2> S4R::naturalGradients(double xi, double eta) const {
    return {{{-.25*(1.-eta), .25*(1.-eta), .25*(1.+eta), -.25*(1.+eta)},
             {-.25*(1.-xi), -.25*(1.+xi), .25*(1.+xi), .25*(1.-xi)}}};
}

const std::vector<std::array<double, 3>>& S4R::surfaceRule() const {
    constexpr double g = 0.57735026918962576451;
    static const std::vector<std::array<double, 3>> points{
        {-g,-g,1.}, {-g,g,1.}, {g,-g,1.}, {g,g,1.}};
    return points;
}

} // namespace DGFEM
