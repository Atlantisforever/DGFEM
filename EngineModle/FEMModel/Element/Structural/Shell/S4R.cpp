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
#include <sstream>
#include <stdexcept>
#include <typeinfo>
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

// 中心归一化指向 n=d/|d| 的导数作用于任意增量。
std::array<double,3> dirGrad(const std::array<double,3>& n, double inv,
                             const std::array<double,3>& v) {
    return inv*(v-dot(n,v)*n);
}

std::array<double,3> meanDir(const std::array<std::array<double,3>,4>& d) {
    return .25*(d[0]+d[1]+d[2]+d[3]);
}

// 对厚度指向插值后归一化，避免大曲率下把指向长度的变化当作弯曲。
std::array<std::array<double,3>,2> dirTanAt(const std::array<std::array<double,3>,4>& d) {
    const auto avg = meanDir(d);
    const auto n = unit(avg);
    const double inv = 1./length(avg);
    return {dirGrad(n,inv,.25*(d[1]-d[0]+d[2]-d[3])),
            dirGrad(n,inv,.25*(d[3]-d[0]+d[2]-d[1]))};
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
    const std::array<double, 3>& normal, double areaRatio, const TimeControl& clock) const {
    // 整体刚体转动不改变此投影。非正时厚向映射失去正定向，不能翻转法向继续积分。
    const double proj = dot(center, normal);
    if (std::isfinite(proj) && proj > 0.) return;
    std::ostringstream msg;
    msg.precision(12);
    msg << "shell midsurface orientation inverted relative to its director"
        << " S4R label=" << getId() << " global=" << globalElementId()
        << " stepTime=" << clock.currentTime() << " dt=" << clock.usedDt()
        << " directorDotNormal=" << proj << " directorNorm=" << length(center)
        << " areaRatio=" << areaRatio << " nodes";
    for (const auto* n : nodes()) msg << ' ' << n->externalId();
    throw std::runtime_error(msg.str());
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

// 从半步速度恢复步初构形。节点转动按空间增量左乘，逆更新用负转角。
void S4R::previousShell(
    const std::array<std::array<double,3>,4>& coords,
    const std::array<std::array<double,3>,4>& dirs,
    const std::array<std::array<double,4>,2>& derivs, double dt,
    std::array<std::array<std::array<double,3>,2>,2>& oldShell,
    std::array<double,3>& oldDir) const {
    std::array<std::array<double,3>,4> prev, normals; // 步初坐标和节点厚度指向
    std::array<double,3> turn; // 反向空间转动增量

    for (int a=0; a<4; ++a) {
        for (int j=0; j<3; ++j) {
            prev[a][j] = coords[a][j] - dt*node(a)->dofVelHalf(j);
            turn[j] = -dt*node(a)->angVelHalf(j);
        }
        normals[a] = rotate(dirs[a],turn);
    }
    oldShell = {tangentsOf(prev,derivs),dirTanAt(normals)};
    oldDir = unit(meanDir(normals));
}

// 标架的列为正交基矢。返回 Log(Q0ᵀ Q1) 的轴向量，采用 SO(3) 最短弧。
// 接近 π 时用对称部分恢复主轴，避免除以接近零的 sin θ。
std::array<double,3> S4R::frameTurn(
    const std::array<std::array<double,3>,3>& prev,
    const std::array<std::array<double,3>,3>& next) {
    std::array<std::array<double,3>,3> rot; // 两端标架间的相对旋转
    std::array<double,3> skew, axis; // 反对称部分的轴向量及半周转动轴
    double sn, cs, angle; // 主转角的正弦、余弦和弧度值
    int k = 0; // 最大对角元下标

    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j) rot[i][j] = dot(prev[i],next[j]);
    skew = {.5*(rot[2][1]-rot[1][2]), .5*(rot[0][2]-rot[2][0]), .5*(rot[1][0]-rot[0][1])};
    sn = length(skew);
    cs = .5*(rot[0][0]+rot[1][1]+rot[2][2]-1.);
    angle = std::atan2(sn,cs);
    if (cs > 0. && sn < 1.e-8) return skew;
    if (cs > -.99) return (angle/sn)*skew;
    for (int i=1; i<3; ++i)
        if (rot[i][i] > rot[k][k]) k = i;
    for (int i=0; i<3; ++i) axis[i] = .5*(rot[k][i]+rot[i][k]);
    axis[k] -= cs;
    if (dot(axis,skew)<0.) angle = -angle;
    return angle*unit(axis);
}

// 取随动标架内的三条协变基。前两条为层面切向，第三条为壳厚指向。
std::array<std::array<double,3>,3> S4R::localLayer(
    const std::array<double,3>& jac, const std::array<double,3>& dir,
    const std::array<std::array<double,3>,3>& basis) {
    return {{{jac[0],0.,0.}, {jac[1],jac[2],0.},
             {dot(dir,basis[0]),dot(dir,basis[1]),dot(dir,basis[2])}}};
}

// source 在局部标架为上三角矩阵。按列解 grad * source = target。
std::array<std::array<double,3>,3> S4R::layerGradient(
    const std::array<std::array<double,3>,3>& source,
    const std::array<std::array<double,3>,3>& target) {
    std::array<std::array<double,3>,3> grad; // [分量][求导方向]

    if (!(source[0][0]>0. && source[1][1]>0. && source[2][2]>1.e-12))
        throw std::runtime_error("singular S4R layer thickness mapping");
    for (int i=0; i<3; ++i) {
        grad[i][0] = target[0][i]/source[0][0];
        grad[i][1] = (target[1][i]-grad[i][0]*source[1][0])/source[1][1];
        grad[i][2] = (target[2][i]-grad[i][0]*source[2][0]-grad[i][1]*source[2][1])/source[2][2];
    }
    return grad;
}

// 标架沿 Q(s)=Q0 Exp(s Log(Q0ᵀQ1)) 转动，只有局部构形在两端之间线性插值。
// 物理速度梯度 L = Qᵀ Q̇ + Ḣ H⁻¹（随动分量）。自旋只进入反对称部分。
void S4R::layerRate(MaterialPointKinematics& kin,
    const std::array<std::array<double,3>,3>& ref,
    const std::array<std::array<double,3>,3>& start,
    const std::array<std::array<double,3>,3>& end,
    const std::array<double,3>& spin, const std::array<double,3>& bend) {
    std::array<std::array<double,3>,3> mid, rate; // 半步协变基和局部变化率
    std::array<double,3> refJac, oldJac, midJac, endJac; // 各时刻的面内三角分量
    double angle; // 步末面内极转角

    for (int i=0; i<3; ++i) {
        mid[i] = .5*(end[i]+start[i]);
        rate[i] = (1./kin.dt)*(end[i]-start[i]);
    }
    refJac = {ref[0][0],ref[1][0],ref[1][1]};
    oldJac = {start[0][0],start[1][0],start[1][1]};
    midJac = {mid[0][0],mid[1][0],mid[1][1]};
    endJac = {end[0][0],end[1][0],end[1][1]};
    kin.deformationGradient = layerGradient(ref,end);
    kin.velocityGradient = layerGradient(mid,rate);
    for (int i=0; i<3; ++i) {
        kin.velocityGradient[(i+2)%3][(i+1)%3] += spin[i];
        kin.velocityGradient[(i+1)%3][(i+2)%3] -= spin[i];
    }
    // Green–Naghdi 应力输运只需局部极转角差，标架的空间转动已由 Q 吸收。
    angle = planePolarAngle(refJac,endJac);
    kin.planeRot = angle-planePolarAngle(refJac,oldJac);
    kin.midPlaneRot = angle-planePolarAngle(refJac,midJac);
    // Koiter–Sanders 分层增量。弯曲对称率不引入附加刚体旋转，子步共用半步曲率率。
    kin.velocityGradient[0][0] += bend[0];
    kin.velocityGradient[1][1] += bend[1];
    kin.velocityGradient[0][1] += .5*bend[2];
    kin.velocityGradient[1][0] += .5*bend[2];
    kin.setShell(surfaceLogStrain(refJac,endJac));
}

std::array<double,3> S4R::advancePoint(
    const Material& mat, MaterialPointState& state, MaterialPointKinematics& kin,
    const std::array<std::array<double,3>,3>& ref,
    const std::array<std::array<double,3>,3>& start,
    const std::array<std::array<double,3>,3>& end,
    const std::array<double,3>& spin, const std::array<double,3>& bend) {
    int count; // 材料积分子步数
    double s, t; // 整步内的比例及距步末的时间
    MaterialPointKinematics sub;
    std::array<std::array<double,3>,3> left, right; // 子步两端的局部协变基
    std::array<double,3> stress; // 平面应力分量

    if (kin.dt==0.) {
        kin.deformationGradient = layerGradient(ref,end);
        kin.velocityGradient = {};
        kin.planeRot = kin.midPlaneRot = 0.;
        kin.setShell(surfaceLogStrain({ref[0][0],ref[1][0],ref[1][1]},
                                      {end[0][0],end[1][0],end[1][1]}));
        return mat.updateMatPointShell(kin,state);
    }
    layerRate(kin,ref,start,end,spin,bend);
    count = mat.shellSubsteps(kin,state);
    if (count<1) throw std::runtime_error("invalid shell substep count");
    if (count==1) return mat.updateMatPointShell(kin,state);

    sub = kin;
    sub.dt = kin.dt/count;
    left = start;
    for (int i=1; i<=count; ++i) {
        s = double(i)/count;
        t = (i-count)*sub.dt;
        sub.stepTime = kin.stepTime+t;
        sub.totalTime = kin.totalTime+t;
        for (int j=0; j<3; ++j) right[j] = (1.-s)*start[j]+s*end[j];
        layerRate(sub,ref,left,right,spin,bend);
        stress = mat.updateMatPointShell(sub,state);
        left = right;
    }
    return stress;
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
    std::array<std::array<double,3>,4> forces;
    std::array<double,3> corr{}; // 归一化指向的二阶变分对四节点的公共贡献
    const auto avg = meanDir(directors);
    const auto n = unit(avg);
    const double inv = 1./length(avg);

    for (int a = 0; a < kNumNodes; ++a) {
        fx = stress[0]*gradient[0][a] + stress[2]*gradient[1][a];
        fy = stress[2]*gradient[0][a] + stress[1]*gradient[1][a];
        forces[a] = volume * (fx * basis[0] + fy * basis[1]);
        const auto& f = forces[a];
        const auto& d = directors[a];
        const auto pd = dirGrad(n,inv,d);
        corr = corr - (.25*inv)*(dot(n,d)*dirGrad(n,inv,f)+dot(n,f)*pd+dot(f,pd)*n);
    }
    for (int a=0; a<kNumNodes; ++a) {
        const auto arm = dirGrad(n,inv,forces[a])+corr;
        loads[0][a] = loads[0][a] + forces[a];
        loads[1][a] = loads[1][a] + height*cross(directors[a],arm);
    }
}

// 空间角速度沿半步中面的梯度给出弯曲率 [κ11, κ22, 2κ12]。刚体转动的梯度为零。
std::array<double,3> S4R::curvatureRate(
    const std::array<std::array<double,3>,2>& start,
    const std::array<std::array<double,3>,2>& end) const {
    std::array<std::array<double,3>,3> prev, next, frame; // 两端与半步正交基
    std::array<double,3> turn, half, jac; // 局部相对转角、空间半转角、共转半步映射
    std::array<std::array<double,4>,2> grad; // 两个切向的形函数导数
    std::array<double,3> omega, rate, k{}; // 节点角速度、法向变化率及工程曲率率
    double u, v; // 法向变化率的切向分量

    // 直接平均空间切向量会在刚体旋转时缩短单元。只平均共转分量。
    prev = tangentBasis(start);
    next = tangentBasis(end);
    turn = frameTurn(prev,next);
    half = .5*(turn[0]*prev[0]+turn[1]*prev[1]+turn[2]*prev[2]);
    for (int j=0; j<3; ++j) frame[j] = rotate(prev[j],half);
    jac = .5*(tangentJacobian(start,prev)+tangentJacobian(end,next));
    grad = cartesianGradients(naturalGradients(),jac);
    for (int a=0; a<kNumNodes; ++a) {
        for (int j=0; j<3; ++j) omega[j] = node(a)->angVelHalf(j);
        rate = cross(omega,frame[2]);
        u = dot(rate,frame[0]);
        v = dot(rate,frame[1]);
        k[0] += grad[0][a]*u;
        k[1] += grad[1][a]*v;
        k[2] += grad[0][a]*v + grad[1][a]*u;
    }
    return k;
}

// 仅用已提交状态确定同一截面的厚度伸长，避免积分点遍历顺序影响力臂。
double S4R::thicknessStretch(const Material& mat) const {
    double logH = 0.; // 加权平均厚度对数应变
    double ratio; // 当前厚度与初始厚度之比
    std::array<double,3> stress; // 平面应力
    for (const auto* p : integrationPoints()) {
        stress = {p->stress(0),p->stress(1),p->stress(2)};
        logH += .5*p->weight()*mat.thicknessLogStrain(stress,*p);
    }
    ratio = std::exp(logH);
    if (!(ratio>0.) || !std::isfinite(ratio)) throw std::runtime_error("invalid shell thickness stretch");
    return ratio;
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
    std::array<std::array<std::array<double,3>,2>,2> oldShell; // 步初中面和指向导数
    std::array<std::array<double,3>,2> tangents, refTan, oldTan; // 各构形的层面切向量
    std::array<std::array<double,3>,3> basis, refBasis, oldBasis; // 对应正交标架
    std::array<std::array<double,3>,3> ref, start, end; // 三个构形的局部层面映射
    std::array<double,3> jacobian, oldDir, spin{}; // 步末映射、步初中心指向和标架角速度
    MaterialPointState* state; // 只在正增量内更新试算点
    std::array<double, 3> stress; // 当前切向基下的平面应力

    offset = section()->offset();
    derivs = naturalGradients();
    curShell = {tangentsOf(current, derivs), dirTanAt(directors)};
    if (kin.dt>0.) previousShell(current,directors,derivs,kin.dt,oldShell,oldDir);
    if (kin.dt > 0.0) trials.reserve(integrationPoints().size());
    std::array<double,3> k{}, bend{}; // 中面曲率率与各截面点的弯曲应变率
    double stretch = 1.; // 当前截面厚度伸长
    if (curvRate_) {
        stretch = thicknessStretch(material);
        if (kin.dt>0.) k = curvatureRate(oldShell[0],curShell[0]);
    }
    curThick = 0.;
    // point 对应当前厚度积分点，并持有该点的应力和材料历史。
    for (MaterialPointState* point : integrationPoints()) {
        height = sectionHeight(*point, referenceThickness, offset);
        tangents = curvRate_ ? curShell[0] : layerTangents(curShell, height);
        basis = tangentBasis(tangents);
        if (dot(basis[2], normal) <= 0.)
            throw std::runtime_error("shell thickness layer inverted relative to its midsurface");

        refTan = curvRate_ ? reference[0] : layerTangents(reference, height);
        refBasis = tangentBasis(refTan);
        jacobian = tangentJacobian(tangents,basis);
        ref = localLayer(tangentJacobian(refTan,refBasis),secDirs[0],refBasis);
        end = localLayer(jacobian,secDirs[1],basis);
        start = end;
        state = point;
        if (kin.dt>0.) {
            oldTan = curvRate_ ? oldShell[0] : layerTangents(oldShell,height);
            oldBasis = tangentBasis(oldTan);
            start = localLayer(tangentJacobian(oldTan,oldBasis),oldDir,oldBasis);
            spin = (1./kin.dt)*frameTurn(oldBasis,basis);
            trials.push_back(point->makeTrial());
            state = trials.back().get();
        }
        height *= stretch;
        bend = height*k;
        stress = advancePoint(material,*state,kin,ref,start,end,spin,bend);
        if (curvRate_) {
            if (!std::isfinite(length(stress))) throw std::runtime_error("non-finite shell stress");
            dz = .5*referenceThickness*point->weight()*stretch;
        } else {
            dz = deformedPointThickness(*state, material, stress, referenceThickness);
        }
        detJ = jacobian[0] * jacobian[2];
        volume = reducedGaussWeight() * detJ * dz;
        gradient = cartesianGradients(derivs, jacobian);
        if (curvRate_) {
            // 与角速度梯度互为虚功共轭。膜力与弯矩共用当前参考面面积和厚度权重。
            std::array<double,3> force;
            double u, v;
            for (int a=0; a<kNumNodes; ++a) {
                u = stress[0]*gradient[0][a]+stress[2]*gradient[1][a];
                v = stress[2]*gradient[0][a]+stress[1]*gradient[1][a];
                force = volume*(u*basis[0]+v*basis[1]);
                loads[0][a] = loads[0][a]+force;
                loads[1][a] = loads[1][a]+height*cross(normal,force);
            }
        } else {
            addSectionPointLoads(stress, gradient, basis, directors, volume, height, loads);
        }

        curThick += dz;
        state->setDetJ(detJ);
    }
    return curThick;
}

double S4R::shearModulus(const Material& material) {
    return material.young() / (2. * (1. + material.poisson()));
}

// 单位四元数取同一半球后归一化求和，即 SO(3) 短弧中点。
// 同时返回相对转轴乘 tan(θ/4)，用于中点转动的精确一阶变分。
void S4R::edgeFrames(
    const std::array<std::array<double,3>,4>& curDirs,
    const std::array<std::array<double,3>,4>& dirs,
    const std::array<std::array<double,3>,4>& rot,
    std::array<std::array<double,3>,4>& initial,
    std::array<std::array<double,3>,4>& mid,
    std::array<std::array<double,3>,4>& bias) const {
    std::array<double,4> w; // 节点四元数的实部
    std::array<std::array<double,3>,4> v; // 节点四元数的虚部
    std::array<double,3> vec, rel; // 中点四元数虚部和相对四元数虚部
    double angle, cs, sign, inv, real; // 节点转角、半角余弦、符号、归一化系数和中点实部
    int a, b; // 有向边端点

    if (!edgeSO3_) {
        // 归一化指向之和的变分也可写成一对反号的力矩修正。
        for (int i=0; i<4; ++i) {
            a = sidePairs[i][0];
            b = sidePairs[i][1];
            initial[i] = unit(dirs[a]+dirs[b]);
            mid[i] = unit(curDirs[a]+curDirs[b]);
            bias[i] = (2./length(curDirs[a]+curDirs[b]))*cross(curDirs[a],mid[i]);
        }
        return;
    }
    for (int i=0; i<4; ++i) {
        angle = length(rot[i]);
        w[i] = std::cos(.5*angle);
        v[i] = (angle<1.e-8 ? .5 : std::sin(.5*angle)/angle)*rot[i];
    }
    for (int i=0; i<4; ++i) {
        a = sidePairs[i][0];
        b = sidePairs[i][1];
        initial[i] = unit(dirs[a]+dirs[b]);
        cs = w[a]*w[b]+dot(v[a],v[b]);
        if (std::abs(cs)<1.e-12) throw std::runtime_error("ambiguous S4R edge half-turn");
        sign = cs<0. ? -1. : 1.;
        inv = 1./std::sqrt(2.*(1.+std::abs(cs)));
        real = inv*(w[a]+sign*w[b]);
        vec = inv*(v[a]+sign*v[b]);
        mid[i] = initial[i]+2.*cross(vec,real*initial[i]+cross(vec,initial[i]));
        rel = w[a]*v[b]-w[b]*v[a]+cross(v[a],v[b]);
        bias[i] = (sign/(1.+std::abs(cs)))*rel;
    }
}

std::array<double, 2> S4R::shearAtCenter(
    const std::array<std::array<double, 3>, kNumNodes>& coordinates,
    const std::array<std::array<double, 3>, kNumNodes>& midDirs,
    const std::array<double, 3>& jacobian) const {
    std::array<double, 2> covariant; // 由边插值得到的 ξ、η 协变横向剪切分量
    int a, b; // 当前边的两个局部节点下标
    std::array<double, 3> side; // 有向边矢量
    double gx, gy; // 换算到两条正交切向基后的横向剪切分量

    covariant = {};
    for (int edge = 0; edge < 4; ++edge) {
        a = sidePairs[edge][0];
        b = sidePairs[edge][1];
        side = coordinates[b] - coordinates[a];
        covariant[edge / 2] += .25 * dot(side, midDirs[edge]);
    }
    gx = covariant[0] / jacobian[0];
    gy = (covariant[1] - jacobian[1] * gx) / jacobian[2];
    return {gx, gy};
}

std::array<std::array<std::array<double, 3>, S4R::kNumNodes>, 2> S4R::transverseShearLoads(
    const std::array<std::array<double, 3>, kNumNodes>& reference,
    const std::array<std::array<double, 3>, kNumNodes>& refDirs,
    const std::array<std::array<double, 3>, kNumNodes>& coordinates,
    const std::array<std::array<double, 3>, kNumNodes>& midDirs,
    const std::array<std::array<double,3>,4>& bias,
    const std::array<double, 3>& jacobian,
    const std::array<double, 2>& shear,
    double stiffness) const {
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> loads; // 横向剪切产生的节点力和力矩
    double eta; // 与 η 协变剪切分量功共轭的量
    double coeff; // 当前边的剪切贡献系数
    std::array<double, 2> flux; // 与 ξ、η 协变剪切分量功共轭的两项
    int a, b; // 当前边的两个局部节点下标
    std::array<double, 3> derivative, side; // 两端成对施加的剪切力、有向边矢量


    // 边序 B、D、A、C。平均剪应变看不到对边反向的剪切，分别控制蝶形和环流模态。
    std::array<double,4> edgeWork{};
    if (hourglassControl()) {
        constexpr double bf[4] = {-.5,.5,-.5,.5};
        constexpr double cc[4] = {1.,-1.,-1.,1.};
        double bend = 0., twist = 0.;
        for (int i=0; i<4; ++i) {
            a = sidePairs[i][0];
            b = sidePairs[i][1];
            const double strain = .5 * (dot(coordinates[b]-coordinates[a],midDirs[i])
                - dot(reference[b]-reference[a],refDirs[i]));
            bend += bf[i]*strain;
            twist += cc[i]*strain;
        }
        // 常 Jacobian 下蝶形模态沿自然坐标线性变化，平方均值为 1/3。
        // 积分方案恢复完整蝶形刚度，旧方案为其 1/4。环流项始终使用弱约束。
        const double det = jacobian[0]*jacobian[2];
        const double mod = stiffness*dot(jacobian,jacobian)/(24.*det*det);
        const double bfK = hgState_ ? mod : .25*mod;
        for (int i=0; i<4; ++i)
            edgeWork[i] = bfK*bf[i]*bend + .00025*mod*cc[i]*twist;
    }
    eta = stiffness * shear[1] / jacobian[2];
    flux = {(stiffness * shear[0] - jacobian[1] * eta) / jacobian[0], eta};
    loads = {};
    for (int edge = 0; edge < 4; ++edge) {
        a = sidePairs[edge][0];
        b = sidePairs[edge][1];
        coeff = .125 * flux[edge / 2] + edgeWork[edge];
        const auto& mid = midDirs[edge];
        derivative = (2.*coeff) * mid;
        side = coordinates[b] - coordinates[a];
        loads[0][a] = loads[0][a] - derivative;
        loads[0][b] = loads[0][b] + derivative;
        // 中点转动对两端转动的导数互为转置，附加力矩反号，合力矩保持不变。
        const auto moment = coeff*cross(mid,side);
        const auto corr = cross(bias[edge],moment);
        loads[1][a] = loads[1][a]+moment-corr;
        loads[1][b] = loads[1][b]+moment+corr;
    }
    return loads;
}

void S4R::enableCurvature() {
    if (!edgeHist_) edgeHist_ = std::make_unique<std::array<std::array<double,3>,4>>();
    curvRate_ = true;
}

// 在边中点对两端空间角速度取平均，再用指数映射推进方向。
// 虚转角也取算术平均，两端分担相同的剪切力矩。
void S4R::advanceEdges(double dt,
    const std::array<std::array<double,3>,4>& dirs,
    std::array<std::array<double,3>,4>& initial,
    std::array<std::array<double,3>,4>& current) const {
    std::array<double,3> turn, prev; // 本增量转角和上次提交的方向
    int a, b;
    for (int i=0; i<4; ++i) {
        a = sidePairs[i][0];
        b = sidePairs[i][1];
        initial[i] = unit(dirs[a]+dirs[b]);
        prev = (*edgeHist_)[i];
        if (dot(prev,prev)==0.) prev = initial[i];
        for (int j=0; j<3; ++j)
            turn[j] = .5*dt*(node(a)->angVelHalf(j)+node(b)->angVelHalf(j));
        current[i] = unit(rotate(prev,turn));
    }
}

void S4R::enableRelaxHg() {
    if (!hgState_) hgState_ = std::make_unique<std::array<double,10>>();
}

// Abaqus Section Controls 给出 Q=∫K(t-s)dq(s)。此处采用单指数近似，
// 平衡膜刚度沿用材料割线修正，瞬时值再乘参考面 A∑|∇N|²。
// 指向模态的瞬时刚度为平衡值两倍。按增量内 q 线性变化精确积分。
// 仅对共转分量作差，刚体旋转不会被当作新的沙漏变形。
void S4R::relaxModes(const std::array<std::array<double,3>,3>& basis,
    double ratio, double shapeK, double dtTau, std::array<double,3>& force,
    std::array<double,3>& dirMode, std::array<double,10>& trial) const {
    double decay, gain, q, z; // 历史衰减、增量权重、模态幅值和支路响应
    std::array<double,3> mem{}, bend{}; // 过滤后的膜和指向模态
    const auto& old = *hgState_;

    decay = std::exp(-dtTau);
    gain = dtTau > 0. ? -std::expm1(-dtTau)/dtTau : 1.;
    for (int i=0; i<5; ++i) {
        q = i<2 ? dot(force,basis[i]) : dot(dirMode,basis[i-2]);
        z = decay*old[i+5] + gain*(q-old[i]);
        trial[i] = q;
        trial[i+5] = z;
        if (i<2) mem = mem + (ratio*(q + (shapeK-1.)*z))*basis[i];
        else bend = bend + (q+z)*basis[i-2];
    }
    force = mem;
    dirMode = bend;
}

double S4R::membraneHg(double area,
    const std::array<std::array<double, kNumNodes>, 2>& grad) const {
    double ratio = 0., weight = 0.; // 已提交截面点的割线刚度加权和与积分权重
    double net = 0., total = 0.; // 面内应变迹的积分与绝对值积分
    double norm2 = 0., trace, w, tension; // 梯度平方和、层应变迹、层权重、净拉伸占比

    // 仅读取步初历史，避免在试算阶段改变本构状态。此项只调节膜沙漏力。
    for (const auto* point : integrationPoints()) {
        w = point->weight();
        trace = point->strain(0) + point->strain(1);
        weight += w;
        ratio += w * point->material()->shellHgRatio(*point);
        net += w * trace;
        total += w * std::abs(trace);
    }
    if (ratio >= weight || total <= 1.e-14 * weight) return 1.;
    for (const auto& row : grad)
        for (double value : row) norm2 += value * value;
    // 工程近似。受压和弯曲用割线模量，净拉伸时逐渐恢复原刚度，上限为弹性值。
    ratio = std::min(1., ratio / weight * area * norm2);
    tension = std::max(0., net) / total;
    return ratio + (1. - ratio) * tension;
}

std::array<std::array<std::array<double, 3>, S4R::kNumNodes>, 2> S4R::hourglassLoads(
    const std::array<std::array<double, 3>, kNumNodes>& reference,
    const std::array<std::array<double, 3>, kNumNodes>& current,
    const std::array<std::array<double, 3>, kNumNodes>& refDirs,
    const std::array<std::array<double, 3>, kNumNodes>& directors,
    const std::array<std::array<double, 3>, 3>& referenceBasis,
    const std::array<std::array<double, 3>, 3>& currentBasis,
    const std::array<std::array<double, kNumNodes>, 2>& referenceGradient,
    const std::array<std::array<double, kNumNodes>, 2>& curGrad,
    double scale,
    double area,
    double thickness, double dtTau, std::array<double,10>& trial) const {
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> loads; // 沙漏控制产生的节点力和力矩
    std::array<double, kNumNodes> mode; // 节点交替模态的权重，随后剔除仿射运动部分
    std::array<double, 3> affine; // 用初始交替权重求得的参考节点坐标加权和
    std::array<double, 3> initial, initDir; // 参考构形的位置及厚度指向模态
    std::array<double, 3> residual; // 扣除共转参考模态后的当前构形残量
    std::array<double, 3> normal; // 模态残量在当前壳面法向上的投影
    std::array<double, 3> force; // 按模态权重分给各节点的稳定化力矢量
    std::array<double, 3> dirMode; // 扣除共转参考模态后的厚度指向残量
    double shapeK = 0.; // 参考面积乘形函数梯度平方和，单位正方形取 2
    double affineX, affineY; // 仿射加权和在两条参考正交切向上的投影
    double span, k, bendK; // 单元面积平方根、平动沙漏刚度和转动沙漏刚度

    std::array<double, 3> torque, spin; // 模态合力矩及随动基底转动对应的节点力

    if (!hourglassControl()) return {};

    // 先剔除仿射运动，再对交替模态施加稳定化力。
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
    // 横向交替位移已由边剪切模态控制，避免重复施加法向刚度。
    if (hgState_) {
        force = residual - normal;
        for (const auto& row : referenceGradient)
            for (double value : row) shapeK += value*value;
        shapeK *= length(cross(reference[2]-reference[0],reference[3]-reference[1]))*.5;
        relaxModes(currentBasis, membraneHg(area,curGrad), shapeK, dtTau, force, dirMode, trial);
        force = k * force;
    } else {
        force = (k * membraneHg(area,curGrad)) * (residual - normal);
    }
    bendK = k * thickness*thickness / 12.;
    // 模态在随动基底中度量。扣除基底转动的虚功，避免翘曲单元产生净内力矩。
    torque = cross(interpolate(current, mode), force)
           + bendK * cross(interpolate(directors, mode), dirMode);
    for (int a = 0; a < kNumNodes; ++a) {
        spin = (curGrad[1][a]*dot(torque,currentBasis[0])
              - curGrad[0][a]*dot(torque,currentBasis[1])) * currentBasis[2]
              + (curGrad[0][a]*dot(torque,currentBasis[2])) * currentBasis[1];
        loads[0][a] = mode[a]*force - spin;
        loads[1][a] = (mode[a] * bendK) * cross(directors[a], dirMode);
    }
    return loads;
}

std::array<std::array<std::array<double, 3>, S4R::kNumNodes>, 2> S4R::drillingLoads(
    const std::array<std::array<double, 3>, kNumNodes>& rotations,
    const std::array<std::array<double, 3>, 3>& referenceBasis,
    const std::array<std::array<double, 3>, kNumNodes>& coords,
    const std::array<std::array<double, kNumNodes>, 2>& refGrad,
    double scale) const {
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> loads{};
    std::array<double,3> f1{}, f2{}; // 面内映射在参考正交基下的两列
    std::array<double,3> q1, q2; // 参考基随节点转动后的方向
    std::array<double,3> p1{}, p2{}; // 与映射两列功共轭的合力
    double skew, coeff; // 切面反对称分量及其罚能导数系数

    for (int a = 1; a < kNumNodes; ++a) {
        f1 = f1 + refGrad[0][a] * (coords[a] - coords[0]);
        f2 = f2 + refGrad[1][a] * (coords[a] - coords[0]);
    }
    // Fox–Simo (1992) 式 55–56 的节点罚项离散。平动和转动取同一能量的变分。
    for (int a = 0; a < kNumNodes; ++a) {
        q1 = rotate(referenceBasis[0], rotations[a]);
        q2 = rotate(referenceBasis[1], rotations[a]);
        skew = .5 * (dot(q1,f2) - dot(q2,f1));
        if (curvRate_) {
            // 对相对角平方求变分。平动力和节点力矩必须同时包含 atan2 的两项导数。
            double c, norm2, factor, h;
            c = .5*(dot(q1,f1)+dot(q2,f2));
            norm2 = c*c+skew*skew;
            if (!(norm2>1.e-20)) throw std::runtime_error("undefined shell drilling angle");
            factor = .0005*scale*std::atan2(skew,c)/norm2;
            coeff = factor*c;
            h = -factor*skew;
            p1 = p1-coeff*q2+h*q1;
            p2 = p2+coeff*q1+h*q2;
            loads[1][a] = coeff*(cross(q1,f2)-cross(q2,f1))+h*(cross(q1,f1)+cross(q2,f2));
            continue;
        }
        coeff = .5 * .001 * scale * skew;
        p1 = p1 - coeff * q2;
        p2 = p2 + coeff * q1;
        loads[1][a] = coeff * (cross(q1,f2) - cross(q2,f1));
    }
    for (int a = 0; a < kNumNodes; ++a)
        loads[0][a] = refGrad[0][a] * p1 + refGrad[1][a] * p2;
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
    if (hgState_) hgState_->fill(0.);
    if (edgeHist_) *edgeHist_ = {};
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
    dirTan = dirTanAt(directors);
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
        tangents = curvRate_ ? reference[0] : layerTangents(reference, height);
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

std::vector<double> S4R::massTerms() const {
    const Material* mat; // 截面绑定的材料基类指针，仍指向实际的派生材料
    const ElementDofLayout* layout; // 单元局部节点和自由度分量的排列
    std::vector<double> mass; // 与布局同序的节点平动质量及转动惯量

    layout = &massInputs(mat);
    try {
        // 按本单元规则积分，返回与局部自由度布局同序的质量与转动惯量。
        mass = explicitMass(*layout, mat);
        return mass;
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
    double detJ;
    return layerBasis(sectionPoint,detJ);
}

std::array<double,3> S4R::sectionLogStrain(int index) const {
    double detJ; // 当前层面积映射
    std::array<double,3> logStr; // 从几何恢复，避免覆盖率型材料的历史变量
    layerBasis(index, detJ, &logStr);
    return logStr;
}

std::array<std::array<double,3>,2> S4R::layerBasis(int sectionPoint, double& detJ,
                                                 std::array<double,3>* logStr) const {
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
    dirTan = dirTanAt(directors);
    current = {midsurface, dirTan};
    sec = section();
    if (!sec || sec->integrationPointsThroughThickness() <= 0)
        throw std::runtime_error("S4R stress basis requires a shell section");
    thickness = sectionThickness();
    height = sectionHeight(*point, thickness, sec->offset());
    tangents = curvRate_ ? midsurface : layerTangents(current, height);
    basis = tangentBasis(tangents);
    if (logStr && curvRate_) {
        // 率式应变按材料点历史输出，不能用中面几何值覆盖弯曲贡献。
        *logStr = {point->strain(0),point->strain(1),point->strain(2)};
    } else if (logStr) {
        std::array<std::array<double,3>,2> refTan; // 同一截面点初始切向量
        std::array<double,3> refJac, curJac; // 初始与当前层面映射
        refTan = layerTangents({tangentsOf(reference, derivs), dirTanAt(refDirs)}, height);
        refJac = tangentJacobian(refTan, tangentBasis(refTan));
        curJac = tangentJacobian(tangents, basis);
        *logStr = surfaceLogStrain(refJac, curJac);
    }
    detJ = length(cross(tangents[0],tangents[1]));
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
    initEdgeNeighbors(kNumNodes); // 四节点壳的四条局部边
}


double S4R::getTimeInc(const Step& step, const TimeControl& clock, double* rawDt) const {
    const double baseDt = getTimeInc();
    const double dt = viscousStableStep(baseDt, step, clock);
    return shellTimeInc(dt, rawDt);
}

std::array<double,2> S4R::geomShear() const {
    const auto ref = referenceCoordinates();
    const auto cur = currentCoordinates(ref);
    const auto grad = naturalGradients();
    const auto refTan = tangentsOf(ref,grad);
    const auto refDir = referenceDirectors(ref);
    std::array<std::array<double,3>,4> initial, mid, bias; // 与内力计算采用同一边标架
    const auto rot = nodalRotations();
    edgeFrames(currentDirectors(refDir,rot),refDir,rot,initial,mid,bias);
    const auto jac = tangentJacobian(refTan,tangentBasis(refTan));
    const auto a = shearAtCenter(ref,initial,jac);
    const auto b = shearAtCenter(cur,mid,jac);
    return {b[0]-a[0],b[1]-a[1]};
}

std::unique_ptr<Element> S4R::makeChild(int id, const std::vector<int>& ids) const {
    auto child = std::make_unique<S4R>(id,ids);
    child->setHourglassControl(hourglassControl());
    child->edgeSO3_ = edgeSO3_;
    if (curvRate_) throw std::runtime_error("incremental S4R edge history requires a fixed mesh");
    return child;
}

namespace {
// 两个有向切平面间的最小转动在目标切向基中的角度。
double mapAngle(const std::array<std::array<double,3>,2>& a,
                const std::array<std::array<double,3>,2>& b) {
    const double x = dot(b[0],a[0])+dot(b[1],a[1]);
    const double y = dot(b[1],a[0])-dot(b[0],a[1]);
    if (!(std::hypot(x,y)>1.e-8)) throw std::runtime_error("ambiguous S4R tangent transport");
    return std::atan2(y,x);
}

bool closeState(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::abs(a-b)<=1.e-10+1.e-7*std::max(std::abs(a),std::abs(b));
}

// 仅接受在同一目标基底下可由一个面内点表示的状态，禁止平均掉塑性历史。
void checkState(const MaterialPointState& a, const MaterialPointState& b) {
    for (int j=0; j<6; ++j)
        if (!closeState(a.stress(j),b.stress(j)) || !closeState(a.strain(j),b.strain(j)))
            throw std::runtime_error("nonuniform section state");
    for (int j=0; j<a.historySize(); ++j)
        if (!closeState(a.history()[j],b.history()[j])) throw std::runtime_error("history mismatch");
    if (a.equivalentPlasticStrain()!=b.equivalentPlasticStrain())
        throw std::runtime_error("nonuniform plastic history");
}
} // namespace

// 横剪由参考面切向基定义。截面偏置时中间截面点与参考面可能不重合。
std::array<double,2> S4R::mappedShear(const S4R& from) const {
    const auto src = from.geomShear();
    const auto grad = naturalGradients();
    const auto a = tangentBasis(tangentsOf(from.currentCoordinates(from.referenceCoordinates()),grad));
    const auto b = tangentBasis(tangentsOf(currentCoordinates(referenceCoordinates()),grad));
    const double angle = mapAngle({a[0],a[1]},{b[0],b[1]});
    const double x = std::cos(angle), y = std::sin(angle);
    const double u = src[0]-from.shearRef_[0], v = src[1]-from.shearRef_[1];
    return {x*u-y*v,y*u+x*v};
}

std::unique_ptr<MaterialPointState> S4R::mappedPoint(const S4R& from, int index) {
    const auto* src = from.integrationPoint(index);
    const auto* dst = integrationPoint(index);
    if (src->material()!=dst->material() || typeid(*src)!=typeid(*dst) ||
        src->historySize()!=dst->historySize() || src->naturalCoords()!=dst->naturalCoords() ||
        src->weight()!=dst->weight())
        throw std::runtime_error("incompatible S4R section point");
    // 面内单点采用分片常量延拓，厚向逐层对应，积分测度按目标当前构形重算。
    double detJ;
    const auto axes = layerBasis(index,detJ);
    if (!std::isfinite(detJ) || detJ<=0.) throw std::runtime_error("invalid mapped S4R Jacobian");
    const double angle = mapAngle(from.stressBasis(index),axes);
    auto trial = src->makeTrial();
    trial->setOwner(this,index);
    trial->setDetJ(detJ);
    trial->material()->mapShell(*trial,angle);
    return trial;
}

void S4R::checkMap() const {
    const int count = numIntegrationPoints();
    if (!section() || section()->composite() ||
        !reducedIntegration() || !integrationPointsValid() || count<=0 ||
        count!=section()->integrationPointsThroughThickness())
        throw std::runtime_error("unsupported S4R mapping layout");
}

const S4R& S4R::mapSource(const Element& from) const {
    const auto* src = dynamic_cast<const S4R*>(&from);
    if (!src || src==this || src->section()!=section() || !src->reducedIntegration() ||
        !src->integrationPointsValid() || src->numIntegrationPoints()!=numIntegrationPoints())
        throw std::runtime_error("incompatible S4R source");
    return *src;
}

void S4R::mapRefine(const Element& parent) {
    checkMap();
    const auto& src = mapSource(parent);
    const auto shear = mappedShear(src);
    for (double value : shear)
        if (!std::isfinite(value)) throw std::runtime_error("unresolved transverse shear");

    // 母单元的面内单点状态逐截面点延拓到子单元。
    std::vector<std::unique_ptr<MaterialPointState>> trials;
    const int count = numIntegrationPoints();
    trials.reserve(count);
    for (int i=0; i<count; ++i) {
        auto point = mappedPoint(src,i);
        checkState(*point,*point);
        trials.push_back(std::move(point));
    }
    commitMap(trials,shear);
}

void S4R::mapCoarsen(const std::vector<const Element*>& children) {
    checkMap();
    if (children.size()!=kNumNodes) throw std::runtime_error("S4R coarsening requires four children");
    if (!children.front()) throw std::runtime_error("incompatible S4R source");
    const auto& first = mapSource(*children.front());
    const auto shear = mappedShear(first);
    for (double value : shear)
        if (!std::isfinite(value)) throw std::runtime_error("unresolved transverse shear");
    const int count = numIntegrationPoints();
    std::vector<std::unique_ptr<MaterialPointState>> trials;
    trials.reserve(count);
    for (int i=0; i<count; ++i) {
        auto point = mappedPoint(first,i);
        checkState(*point,*point);
        trials.push_back(std::move(point));
    }

    // 所有子单元先转到母单元基底，再检查母单元能否表示这些状态。
    for (auto it=children.begin()+1; it!=children.end(); ++it) {
        const auto* elem = *it;
        if (!elem || std::find(children.begin(),it,elem)!=it)
            throw std::runtime_error("incompatible S4R source");
        const auto& src = mapSource(*elem);
        const auto value = mappedShear(src);
        for (int i=0; i<2; ++i)
            if (!closeState(shear[i],value[i])) throw std::runtime_error("unresolved transverse shear");
        for (int i=0; i<count; ++i) {
            checkState(*trials[i],*mappedPoint(src,i));
        }
    }
    commitMap(trials,shear);
}

void S4R::commitMap(const std::vector<std::unique_ptr<MaterialPointState>>& points,
                    const std::array<double,2>& shear) {
    // 全部截面点通过后才提交，保留目标积分点地址、权重和坐标。
    const auto geom = geomShear();
    shearRef_ = {geom[0]-shear[0],geom[1]-shear[1]};
    for (int i=0; i<numIntegrationPoints(); ++i) integrationPoint(i)->commitTrial(*points[i]);
}

void S4R::getIntForce(const Step& step, TimeControl* clock) const {
    std::array<double,10> hgTrial; // 所有节点力和截面点试算成功后再提交
    double dtTau = 0.; // 本次已用增量与参考单元剪切波穿越时间之比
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
    std::array<std::array<double,3>,4> refEdge, curEdge, bias; // 初始和当前边指向、力矩修正系数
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
    const double areaRatio = (curJac[0]*curJac[2]) / (refJac[0]*refJac[2]);
    validateDirectorOrientation(secDirs[1], curBasis[2], areaRatio, *clock);

    secDirs = {unit(secDirs[0]),unit(secDirs[1])};
    refDirTan = dirTanAt(refDirs);
    refShell = {refTan, refDirTan};
    kin.dt = clock->usedDt();
    kin.stepTime = clock->currentTime();
    kin.totalTime = clock->analysisTime();
    kin.nlgeom = step.nlgeom();
    // 逐截面点计算面内极转角增量，供弹性和弹塑性材料按 Green–Naghdi 率更新应力，再积分内力和力矩。
    secLoads = {};
    curThick = integrateSection(*material, refShell, current, curBasis[2],
                                directors, secDirs, refThick, kin, secLoads, trials);

    detJ = curJac[0] * curJac[2];
    area = reducedGaussWeight() * detJ;
    shear = shearModulus(*material);
    if (curvRate_ && !edgeSO3_) {
        advanceEdges(kin.dt,refDirs,refEdge,curEdge);
        bias = {};
    } else {
        edgeFrames(directors,refDirs,rotations,refEdge,curEdge,bias);
    }
    refShear = shearAtCenter(reference, refEdge, refJac);
    curShear = shearAtCenter(current, curEdge, refJac);
    shearStr = {curShear[0] - refShear[0] - shearRef_[0], curShear[1] - refShear[1] - shearRef_[1]};
    // 用同一参考度量计算协变剪应变和其功共轭力。
    shearK = (5./6.) * shear * refThick * reducedGaussWeight() * refJac[0] * refJac[2];
    shearLoads = transverseShearLoads(reference, refEdge, current, curEdge, bias, refJac, shearStr, shearK);

    refGrad = cartesianGradients(derivs, refJac);
    curGrad = cartesianGradients(derivs, curJac);
    stabScale = shear * curThick * area;
    hourglass = {};
    if (hourglassControl()) {
        if (hgState_)
            dtTau = kin.dt * std::sqrt(shear / (material->density() * reducedGaussWeight() * refJac[0] * refJac[2]));
        hourglass = hourglassLoads(reference, current, refDirs, directors, refBasis, curBasis,
                                   refGrad, curGrad, stabScale, area, curThick, dtTau, hgTrial);
    }
    drilling = drillingLoads(rotations, refBasis, current, refGrad,
                             shear * refThick * reducedGaussWeight() * refJac[0] * refJac[2]);

    assembleNodalLoads(secLoads, shearLoads, hourglass, drilling);
    addRotaryDamping(step, *clock, *material);
    for (std::size_t i = 0; i < trials.size(); ++i)
        integrationPoints()[i]->commitTrial(*trials[i]);
    if (hgState_ && hourglassControl() && kin.dt > 0.) *hgState_ = hgTrial;
    if (curvRate_ && !edgeSO3_ && kin.dt>0.) *edgeHist_ = curEdge;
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
