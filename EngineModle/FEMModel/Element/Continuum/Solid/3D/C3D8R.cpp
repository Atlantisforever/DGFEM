#include "C3D8R.h"

#include "Core/BulkViscosity.h"
#include "Core/Material.h"
#include "Core/MaterialPointKinematics.h"
#include "Core/Node.h"
#include "Core/Section.h"
#include "Core/Step.h"
#include "Core/TimeControl.h"
#include "EngineModle/FEMModel/Boundary/Load.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DGFEM {
namespace {

// 按 INP 节点顺序排列的自然坐标符号，也用于生成八个高斯点和沙漏模态。
constexpr int signs[C3D8R::kNumNodes][3] = {
    {-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
    {-1, -1,  1}, {1, -1,  1}, {1, 1,  1}, {-1, 1,  1}
};
// 张量下标对应的本构槽位，顺序为 11、22、33、12、13、23。
constexpr int stressSlot[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
// 以 ξ、η、ζ 正向排列的四条平行自然边。每条边上两个形函数的该向导数互为相反数。
constexpr int edges[3][4][2] = {
    {{0,1}, {3,2}, {4,5}, {7,6}},
    {{0,3}, {1,2}, {4,7}, {5,6}},
    {{0,4}, {1,5}, {2,6}, {3,7}}
};
constexpr double gauss = 0.57735026918962576451;
constexpr double centerWeight = 8.0; // [-1, 1]^3 单点积分的权重
constexpr int numHourglassModes = 4;
// Abaqus S1 至 S6 的面节点，局部下标从 0 开始，按叉积朝外的顺序排列。
constexpr std::array<int, 4> faceNodes[] = {
    {0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
    {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}
};

std::array<double, 3> cross(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// 三组对应边的向量各自完全相等时，三线性映射退化为仿射映射。
// 不用容差判断，轻微翘曲仍走八点积分。
bool affineBrick(const std::array<std::array<double,3>,C3D8R::kNumNodes>& coords) {
    for (const auto& group : edges) {
        for (int i=0; i<3; ++i) {
            const double span = coords[group[0][1]][i] - coords[group[0][0]][i];
            for (int k=1; k<4; ++k) {
                if (coords[group[k][1]][i] - coords[group[k][0]][i] != span) return false;
            }
        }
    }
    return true;
}

} // namespace

std::array<int,4> C3D8R::faceIds(const std::string& label) {
    if (label.size()!=2 || label[0]!='S' || label[1]<'1' || label[1]>'6')
        throw std::invalid_argument("expected a brick face S1..S6");
    return faceNodes[label[1]-'1'];
}

ContactFace C3D8R::contactFace(const std::string& label) const {
    if (label.size()!=2 || label[0]!='S' || label[1]<'1' || label[1]>'6')
        return Element::contactFace(label);
    ContactFace face;
    face.count = 4;
    face.solid = true;
    const auto ids = faceIds(label);
    for (int i=0; i<4; ++i) face.nodes[i] = node(ids[i]);
    // 参考面面积的平方根仅用于刚度估计，实体接触面没有附加厚度。
    std::array<double,3> a, b;
    for (int i=0; i<3; ++i) {
        a[i] = face.nodes[2]->coords()[i] - face.nodes[0]->coords()[i];
        b[i] = face.nodes[3]->coords()[i] - face.nodes[1]->coords()[i];
    }
    const auto n = cross(a,b);
    face.scale = std::sqrt(.5*std::sqrt(dot(n,n)));
    return face;
}

C3D8R::C3D8R(int id, const std::vector<int>& nodeIds)
    : C3D8R(id, nodeIds, "C3D8R") {}

C3D8R::C3D8R(int id, const std::vector<int>& nodeIds, const char* type)
    : Solid3DElement(id, type, nodeIds, 12, kNumGaussReduced, true) {}

void C3D8R::validateForceInputs(const Step& step, const TimeControl* clock) const {
    if (!clock || !integrationPointsValid() || numIntegrationPoints() != kNumGaussReduced || !step.nlgeom()) {
        throw std::runtime_error("C3D8R requires an initialized explicit step with NLGEOM=YES");
    }
}

const Material& C3D8R::solidMaterial(const Material* material) const {
    if (!material || !material->supportsSolidStress()) {
        throw std::runtime_error("C3D8R requires a material with a three-dimensional stress update");
    }
    if (!std::isfinite(material->young()) || material->young() <= 0.0 ||
        !std::isfinite(material->poisson()) || material->poisson() <= -1.0 || material->poisson() >= 0.5 ||
        !std::isfinite(material->density()) || material->density() <= 0.0) {
        throw std::runtime_error("C3D8R requires valid E, Poisson ratio and positive density");
    }
    return *material;
}

std::array<std::array<double, 3>, C3D8R::kNumNodes> C3D8R::referenceCoordinates() const {
    std::array<std::array<double, 3>, kNumNodes> coords; // [局部节点][空间分量]，参考构形
    const Node* nd; // 当前局部节点

    if (!topologyBound() || numNodes() != kNumNodes) {
        throw std::runtime_error("C3D8R requires eight bound nodes");
    }
    for (int a = 0; a < kNumNodes; ++a) {
        nd = node(a);
        coords[a] = {nd->x(), nd->y(), nd->z()};
    }
    return coords;
}

std::array<std::array<double, 3>, C3D8R::kNumNodes> C3D8R::currentCoordinates(
    const std::array<std::array<double, 3>, kNumNodes>& reference) const {
    std::array<std::array<double, 3>, kNumNodes> coords; // 参考坐标叠加节点平动位移
    const Node* nd; // 当前局部节点

    coords = reference;
    for (int a = 0; a < kNumNodes; ++a) {
        nd = node(a);
        for (int i = 0; i < 3; ++i) {
            coords[a][i] += nd->dof(i);
        }
    }
    return coords;
}

void C3D8R::shapeAt(const std::array<double, 3>& natural,
                    std::array<double, kNumNodes>& values,
                    std::array<std::array<double, 3>, kNumNodes>& derivs) {
    double r, s, t; // 三个自然方向的节点插值因子

    for (int a = 0; a < kNumNodes; ++a) {
        r = 1.0 + signs[a][0] * natural[0];
        s = 1.0 + signs[a][1] * natural[1];
        t = 1.0 + signs[a][2] * natural[2];
        values[a] = 0.125 * r * s * t;
        derivs[a] = {0.125 * signs[a][0] * s * t, 0.125 * signs[a][1] * r * t,
                     0.125 * signs[a][2] * r * s};
    }
}

void C3D8R::addGeometryPoint(const std::array<std::array<double, 3>, kNumNodes>& coords,
                             const std::array<double, 3>& natural, Geometry& geom) {
    std::array<double, kNumNodes> values; // 积分点处各节点的形函数值
    std::array<std::array<double, 3>, kNumNodes> derivs; // [节点][自然方向] 的形函数导数
    std::array<std::array<double, 3>, 3> jac{}, cof; // 雅可比矩阵及其余子式矩阵
    double det; // 自然坐标到空间坐标的体积积分因子

    shapeAt(natural, values, derivs);
    // 先作边向量再加权，避免轴向伸缩时无关的坐标分量相消后留下虚假剪切。
    for (int q = 0; q < 3; ++q) {
        for (const auto& edge : edges[q]) {
            const int a = edge[0], b = edge[1];
            for (int i = 0; i < 3; ++i) {
                jac[q][i] += derivs[b][q] * (coords[b][i] - coords[a][i]);
            }
        }
    }
    cof = {cross(jac[1], jac[2]), cross(jac[2], jac[0]), cross(jac[0], jac[1])};
    det = dot(jac[0], cof[0]);
    if (!std::isfinite(det) || det <= 0.0) {
        throw std::runtime_error("C3D8R has a non-positive or non-finite Jacobian");
    }

    // 八点体积积分的权重均为 1。余子式包含雅可比行列式，可直接累加空间梯度积分。
    geom.volume += det;
    for (int a = 0; a < kNumNodes; ++a) {
        geom.nodeVol[a] += values[a] * det;
        for (int i = 0; i < 3; ++i) {
            for (int q = 0; q < 3; ++q) {
                geom.grad[a][i] += derivs[a][q] * cof[q][i];
            }
        }
    }
}

C3D8R::Geometry C3D8R::integrateGeometry(const std::array<std::array<double, 3>, kNumNodes>& coords) {
    Geometry geom; // 当前构形的积分体积、节点体积和体积平均梯度
    std::array<double, 3> natural; // 高斯点的三个自然坐标

    // 常 Jacobian 下，N 和自然导数对每个变量至多一次，中心值就是体积平均值。
    // 直接保留成对梯度的对称性，避免八点累加顺序在轴向加载下引入剪应力。
    if (affineBrick(coords)) {
        addGeometryPoint(coords, {0.,0.,0.}, geom);
        geom.volume *= centerWeight;
        for (auto& value : geom.nodeVol) value *= centerWeight;
        for (auto& grad : geom.grad)
            for (auto& value : grad) value *= centerWeight;
    } else {
        for (const auto& q : signs) {
            natural = {q[0] * gauss, q[1] * gauss, q[2] * gauss};
            addGeometryPoint(coords, natural, geom);
        }
    }
    if (!std::isfinite(geom.volume)) {
        throw std::runtime_error("C3D8R has a non-finite volume");
    }
    for (auto& grad : geom.grad) {
        for (double& value : grad) {
            value /= geom.volume;
        }
    }
    return geom;
}

void C3D8R::initializeIntegrationPoints(const Material& mat) {
    std::array<std::array<double, 3>, kNumNodes> reference; // 节点参考坐标
    Geometry geom; // 参考体积，用于设置均匀应变积分点的等效雅可比行列式
    MaterialPointState* point; // 由单元持有的均匀应变积分点

    reference = referenceCoordinates();
    geom = integrateGeometry(reference);
    point = allocateIntegrationPoints(mat).front();
    point->setWeight(centerWeight);
    point->setDetJ(geom.volume / centerWeight);
}

std::vector<double> C3D8R::massTerms() const {
    const Material* mat; // 截面绑定的材料，经材料基类接口访问
    const ElementDofLayout* layout; // 局部节点与自由度在质量向量中的排列
    std::vector<double> mass; // 与自由度布局同序的节点集中质量

    layout = &massInputs(mat);
    if (!mat) failMass("missing brick material");
    if (!hasHeat()) mat = &solidMaterial(mat);
    mass = explicitMass(*layout, *mat);
    return mass;
}

std::vector<double> C3D8R::explicitMass(const ElementDofLayout& layout, const Material& material) const {
    std::array<std::array<double, 3>, kNumNodes> reference; // 节点参考坐标
    Geometry geom; // 形函数体积积分提供各节点的质量分配权重
    std::vector<double> mass; // 同一节点的各平动分量使用同一集中质量

    reference = referenceCoordinates();
    geom = integrateGeometry(reference);
    const double rho = refDensity(material,geom);
    mass.reserve(layout.entries.size());
    for (const ElementDofEntry& entry : layout.entries) {
        mass.push_back(entry.component == Node::kDofTemperature ? 0. :
                       rho * geom.nodeVol[entry.nodeIndex]);
    }
    return mass;
}

double C3D8R::gradNorm(const Geometry& geom) {
    double norm; // 所有节点平均形函数梯度的平方和

    norm = 0.0;
    for (const auto& grad : geom.grad) {
        norm += dot(grad, grad);
    }
    return norm;
}

double C3D8R::characteristicLength(const Geometry& geom) {
    return std::sqrt(1.5 / gradNorm(geom));
}

double C3D8R::characteristicLength(const double* coords) const {
    std::array<std::array<double, 3>, kNumNodes> points; // [局部节点][空间分量] 的输入坐标
    Geometry geom; // 输入构形的体积与平均梯度

    for (int a = 0; a < kNumNodes; ++a) {
        for (int i = 0; i < 3; ++i) {
            points[a][i] = coords[3 * a + i];
        }
    }
    geom = integrateGeometry(points);
    return characteristicLength(geom);
}

// 质量、波速和体黏性统一使用参考密度，避免升温引入虚假质量。
double C3D8R::refDensity(const Material& mat, const Geometry& geom) const {
    double t0, rho;
    t0 = 0.;
    if (!mat.heat().rho.empty()) {
        for (int a=0; a<kNumNodes; ++a) t0 += geom.nodeVol[a]*node(a)->initTemp();
    }
    rho = mat.densityAt(t0/geom.volume);
    if (!(rho>0.) || !std::isfinite(rho)) failMass("invalid brick density");
    return rho;
}

double C3D8R::waveSpeed(const Material& material, double density) const {
    double young, poisson; // 弹性模量和泊松比

    const auto props = material.elasticAt(newTemp_);
    young = props[0];
    poisson = props[1];
    return std::sqrt(young * (1.0 - poisson) /
                     ((1.0 + poisson) * (1.0 - 2.0 * poisson) * density));
}

double C3D8R::getTimeInc() const {
    return stableTimeInc(nullptr, 0.0);
}

double C3D8R::getTimeInc(const Step& step, const TimeControl& clock, double* rawDt) const {
    const double dt = stableTimeInc(step.bulkViscosity(), clock.usedDt());
    if (rawDt) *rawDt = dt;
    return dt;
}

double C3D8R::stableTimeInc(const BulkViscosity* visc, double dt) const {
    const Material* mat; // 校验后的截面材料
    std::array<std::array<double, 3>, kNumNodes> refCoords, curCoords; // 参考与当前节点坐标
    Geometry ref, cur; // 参考与当前构形的积分几何量
    double minMass, density, speed; // 最小节点质量、当前密度、纵波波速
    double bound, norm; // 刚度估计上界、沙漏模态分量的平方和
    std::array<double, kNumNodes> gamma; // 当前沙漏模态的节点系数
    double baseDt, ratio; // 无黏性稳定增量与最高体积变形模态的临界阻尼比

    mat = &solidMaterial(section() ? section()->material() : nullptr);
    refCoords = referenceCoordinates();
    curCoords = currentCoordinates(refCoords);
    ref = integrateGeometry(refCoords);
    cur = integrateGeometry(curCoords);

    const double rho0 = refDensity(*mat,ref);
    minMass = rho0 * *std::min_element(ref.nodeVol.begin(), ref.nodeVol.end());
    density = rho0 * ref.volume / cur.volume;
    speed = waveSpeed(*mat, density);
    bound = cur.volume * density * speed * speed * gradNorm(cur);
    if (hourglassControl()) {
        norm = 0.0;
        for (int mode = 0; mode < numHourglassModes; ++mode) {
            gamma = hourglassMode(refCoords, ref, mode);
            for (double value : gamma) {
                norm += value * value;
            }
        }
        bound += hourglassStiffness(ref, *mat) * norm;
    }

    // 用材料与沙漏模态的刚度估计上界以及最小节点质量估算稳定步长。
    baseDt = 1.2 * std::sqrt(minMass / bound);
    if (!visc) return baseDt;

    ratio = visc->linear();
    if (visc->quadratic() > 0.0) {
        std::array<std::array<double, 3>, kNumNodes> midCoords, vel; // 半步构形和速度
        Geometry mid; // 压缩率与黏性力采用同一中点积分几何
        double rate, midSpeed, scaled; // 体积应变率、波速和无量纲体积应变率

        midpointMotion(curCoords, dt, midCoords, vel);
        mid = dt > 0.0 ? integrateGeometry(midCoords) : cur;
        rate = volumeRate(mid, vel);
        midSpeed = waveSpeed(*mat, rho0 * ref.volume / mid.volume);
        scaled = characteristicLength(mid) * rate / midSpeed;
        ratio = visc->dampingRatio(scaled);
    }
    // 中心差分因子 sqrt(1 + ratio²) - ratio 的等价形式，避免相减损失精度。
    return baseDt / (std::hypot(1.0, ratio) + ratio);
}

void C3D8R::midpointMotion(const std::array<std::array<double, 3>, kNumNodes>& current, double dt,
                           std::array<std::array<double, 3>, kNumNodes>& midpoint,
                           std::array<std::array<double, 3>, kNumNodes>& velocity) const {
    const Node* nd; // 当前局部节点

    midpoint = current;
    for (int a = 0; a < kNumNodes; ++a) {
        nd = node(a);
        for (int i = 0; i < 3; ++i) {
            // 首次力评估使用步初速度。有时间增量时用半步速度回推中点坐标。
            velocity[a][i] = dt > 0.0 ? nd->dofVelHalf(i) : nd->dofVel(i);
            midpoint[a][i] -= 0.5 * dt * velocity[a][i];
        }
    }
}

void C3D8R::buildKinematics(const std::array<std::array<double, 3>, kNumNodes>& current,
                            const std::array<std::array<double, 3>, kNumNodes>& velocity,
                            const Geometry& reference, const Geometry& midpoint,
                            MaterialPointKinematics& kin) {
    int slot; // 对称张量分量在本构数组中的位置

    // 速度梯度用中点构形，变形梯度用参考构形。减去首节点的值以消去刚体平移。
    for (int a = 0; a < kNumNodes; ++a) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                kin.velocityGradient[i][j] += (velocity[a][i] - velocity[0][i]) * midpoint.grad[a][j];
                kin.deformationGradient[i][j] += (current[a][i] - current[0][i]) * reference.grad[a][j];
            }
        }
    }
    // 本构接口接收法向应变率、工程剪应变率与对应的时间增量。
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            slot = stressSlot[i][j];
            kin.strainRate[slot] = kin.velocityGradient[i][j];
            if (i != j) {
                kin.strainRate[slot] += kin.velocityGradient[j][i];
            }
            kin.strainIncrement[slot] = kin.dt * kin.strainRate[slot];
        }
    }
}

double C3D8R::volumeRate(const Geometry& geom,
                         const std::array<std::array<double, 3>, kNumNodes>& vel) {
    double rate = 0.0; // 中点速度梯度的迹，扣除刚体平移。
    for (int a = 0; a < kNumNodes; ++a) {
        for (int i = 0; i < Node::kNDofTrans; ++i) {
            rate += (vel[a][i] - vel[0][i]) * geom.grad[a][i];
        }
    }
    return rate;
}

std::unique_ptr<MaterialPointState> C3D8R::updateMaterialPoint(
    const Material& material, const MaterialPointKinematics& kin,
    const Geometry& current, const MaterialPointState& point) {
    std::unique_ptr<MaterialPointState> trial; // 本增量的应力和历史变量，装配完成后提交

    trial = point.makeTrial();
    material.updateMatPointSolid(kin, *trial);
    trial->setDetJ(current.volume / centerWeight);
    return trial;
}

std::array<double, C3D8R::kNumNodes> C3D8R::hourglassMode(
    const std::array<std::array<double, 3>, kNumNodes>& reference, const Geometry& geom, int mode) {
    std::array<double, kNumNodes> gamma; // 去除均匀位移梯度后的沙漏模态系数
    std::array<double, 3> proj{}; // 沙漏模态对参考坐标的投影
    const int* q; // 当前局部节点的自然坐标符号
    int h; // 双线性模态的节点系数

    for (int a = 0; a < kNumNodes; ++a) {
        q = signs[a];
        h = q[mode % 3] * q[(mode + 1) % 3];
        gamma[a] = mode == numHourglassModes - 1 ? h * q[2] : h;
        for (int i = 0; i < 3; ++i) {
            proj[i] += gamma[a] * (reference[a][i] - reference[0][i]);
        }
    }
    // 从双线性和三线性模态中扣除均匀位移梯度，使仿射变形不产生沙漏力。
    for (int a = 0; a < kNumNodes; ++a) {
        gamma[a] -= dot(geom.grad[a], proj);
    }
    return gamma;
}

double C3D8R::hourglassStiffness(const Geometry& geom, const Material& material) const {
    double shear; // 材料剪切模量

    const auto props = material.elasticAt(newTemp_);
    shear = props[0]/(2.*(1.+props[1]));
    return 0.1 * shear * geom.volume * gradNorm(geom);
}

void C3D8R::addHourglassLoads(const std::array<std::array<double, 3>, kNumNodes>& coords,
                              const std::array<std::array<double, 3>, kNumNodes>& motion,
                              const Geometry& geom, double factor, const MaterialPointKinematics& kin,
                              std::array<std::array<double, 3>, kNumNodes>& loads) const {
    std::array<std::array<double,kNumNodes>,numHourglassModes> gamma; // 各沙漏模态的节点投影
    std::array<std::array<double,3>,numHourglassModes> ampl{}; // 各模态的三向振幅

    for (int mode = 0; mode < numHourglassModes; ++mode) {
        gamma[mode] = hourglassMode(coords, geom, mode);
        for (int a = 0; a < kNumNodes; ++a) {
            for (int i = 0; i < 3; ++i) {
                ampl[mode][i] += gamma[mode][a] * (motion[a][i] - motion[0][i]);
            }
        }
    }
    for (auto& mode : ampl)
        for (double& value : mode) value *= factor;
    relaxModes(kin,ampl);
    for (int mode = 0; mode < numHourglassModes; ++mode) {
        for (int a = 0; a < kNumNodes; ++a) {
            for (int i = 0; i < 3; ++i) {
                loads[a][i] += gamma[mode][a] * ampl[mode][i];
            }
        }
    }
}

std::array<std::array<double, 3>, C3D8R::kNumNodes> C3D8R::stressLoads(
    const MaterialPointState& point, const Geometry& current) {
    std::array<std::array<double, 3>, kNumNodes> loads{}; // 柯西应力在当前体积上的等效节点力

    for (int a = 0; a < kNumNodes; ++a) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                loads[a][i] += current.volume * point.stress(stressSlot[i][j]) * current.grad[a][j];
            }
        }
    }
    return loads;
}

double C3D8R::viscousStress(const BulkViscosity* viscosity, const Material& material,
                            const Geometry& midpoint, double density, double trace) const {
    double length, speed, scaled; // 中点特征长度、膨胀波速和无量纲体积应变率

    if (!viscosity) {
        return 0.0;
    }
    length = viscLength(midpoint);
    speed = waveSpeed(material, density);
    scaled = length * trace / speed;
    // 展开后，压缩侧的二次黏性应力为 -ρ (b2 L div(v))²。
    return density * speed * length * trace * viscosity->dampingRatio(scaled);
}

void C3D8R::assembleNodalLoads(const std::array<std::array<double, 3>, kNumNodes>& loads,
                               const Geometry& current, double damping) const {
    Node* nd; // 接收内力与体积黏性阻尼力的局部节点

    for (int a = 0; a < kNumNodes; ++a) {
        nd = node(a);
        for (int i = 0; i < 3; ++i) {
            nd->addIntForce(i, loads[a][i]);
            nd->addDampForce(i, damping * current.volume * current.grad[a][i]);
        }
    }
}

void C3D8R::getIntForce(const Step& step, TimeControl* clock) const {
    const Material* mat; // 用虚函数更新三维应力的截面材料
    MaterialPointKinematics kin; // 本构输入，包括时间、速度梯度和应变率
    std::array<std::array<double, 3>, kNumNodes> refCoords, curCoords, midCoords; // 三个构形的节点坐标
    std::array<std::array<double, 3>, kNumNodes> velocity, loads; // 节点速度与等效节点内力
    Geometry ref, cur, mid; // 三个构形的积分体积与平均形函数梯度
    MaterialPointState* point; // 单元唯一的材料积分点
    std::unique_ptr<MaterialPointState> trial; // 本增量的试算积分点状态
    const MaterialPointState* state; // 本次内力使用的积分点状态
    double stiff, trace, density, damping; // 沙漏刚度、体积应变率、中点密度、体积黏性应力

    if (!meshActive()) return;
    validateForceInputs(step, clock);
    mat = &solidMaterial(section() ? section()->material() : nullptr);
    kin.coupled = hasHeat() && step.heat().explicitTD;
    kin.oldTemp = oldTemp_;
    kin.newTemp = newTemp_;
    kin.dt = clock->usedDt();
    kin.stepTime = clock->currentTime();
    kin.totalTime = clock->analysisTime();
    kin.nlgeom = step.nlgeom();

    // 第 1 步。准备参考、当前和半步中点构形，计算本构所需的运动学量。
    refCoords = referenceCoordinates();
    curCoords = currentCoordinates(refCoords);
    ref = integrateGeometry(refCoords);
    cur = integrateGeometry(curCoords);
    midpointMotion(curCoords, kin.dt, midCoords, velocity);
    mid = kin.dt > 0.0 ? integrateGeometry(midCoords) : cur;
    // 速度均为半步值，截面精度控制只改变速度梯度的空间构形。
    buildKinematics(curCoords, velocity, ref, section()->secondOrder() ? mid : cur, kin);
    kin.volRatio = cur.volume/ref.volume;
    kin.endGrad = !section()->secondOrder();

    // 第 2 步。材料通过虚函数更新；步初直接使用积分点已有应力。
    point = integrationPoint(0);
    if (kin.dt > 0.0) {
        trial = updateMaterialPoint(*mat, kin, cur, *point);
    }
    state = trial ? trial.get() : point;

    // 第 3 步。计算应力内力、沙漏力与体积黏性，装配后提交积分点状态。
    loads = stressLoads(*state, cur);
    if (hourglassControl()) {
        if (incrementalModes()) {
            // 当前构形的沙漏形向量同时用于速度投影和力回装，消除线性场与刚体速度。
            stiff = hourglassStiffness(cur, *mat);
            addHourglassLoads(curCoords, velocity, cur, stiff * kin.dt, kin, loads);
        } else {
            stiff = hourglassStiffness(ref, *mat);
            addHourglassLoads(refCoords, curCoords, ref, stiff, kin, loads);
        }
    }
    // 体积黏性与应变率使用同一构形。密度、传播长度和散度必须同时切换。
    const Geometry& rateGeom = kin.endGrad ? cur : mid;
    trace = volumeRate(rateGeom, velocity);
    density = refDensity(*mat,ref) * ref.volume / rateGeom.volume;
    damping = viscousStress(step.bulkViscosity(), *mat, rateGeom, density, trace);
    // 每个分析步的零时长力评估用物理密度。实际推进时再按质量倍率修正体积黏性。
    // 零时长不改变已继承的应力和温度，动力学方程仍使用已缩放的节点质量。
    if (kin.dt>0.) damping *= std::sqrt(massScale());
    assembleNodalLoads(loads, cur, damping);
    if (trial) {
        point->commitTrial(*trial);
    }
}

int C3D8R::pressureFace(const DistributedLoad& load, const std::string& face) {
    const std::string* tag; // DSLOAD 从表面定义取 S1-S6，DLOAD 从载荷标签取 P1-P6
    char prefix;

    if (load.surface() && load.label() != "P") {
        throw std::runtime_error("C3D8R supports DSLOAD pressure P, received '" + load.label() + "'");
    }
    tag = load.surface() ? &face : &load.label();
    prefix = load.surface() ? 'S' : 'P';
    if (tag->size() != 2 || (*tag)[0] != prefix || (*tag)[1] < '1' || (*tag)[1] > '6') {
        throw std::runtime_error("invalid C3D8R pressure face '" + *tag + "'");
    }
    return (*tag)[1] - '1';
}

void C3D8R::addPressurePoint(const std::array<std::array<double, 3>, 4>& coords,
                            double xi, double eta, double pressure,
                            std::array<std::array<double, 3>, 4>& forces) {
    std::array<double, 4> values; // 面高斯点的双线性形函数值
    std::array<double, 3> tanXi{}, tanEta{}, area; // 两条切向量和朝外的面积向量
    double r, s, dXi, dEta; // 插值因子和形函数对两个面自然坐标的导数
    double areaSq, scale; // 面积向量的模长平方和节点载荷系数
    double delta; // 相对面首节点的坐标分量

    for (int a = 0; a < 4; ++a) {
        r = 1.0 + signs[a][0] * xi;
        s = 1.0 + signs[a][1] * eta;
        values[a] = 0.25 * r * s;
        dXi = 0.25 * signs[a][0] * s;
        dEta = 0.25 * signs[a][1] * r;
        for (int i = 0; i < 3; ++i) {
            delta = coords[a][i] - coords[0][i];
            tanXi[i] += dXi * delta;
            tanEta[i] += dEta * delta;
        }
    }
    area = cross(tanXi, tanEta);
    areaSq = dot(area, area);
    if (!std::isfinite(areaSq) || areaSq <= 0.0) {
        throw std::runtime_error("C3D8R pressure face has an invalid area Jacobian");
    }
    // 高斯权重为 1，正压力沿面外法向的反方向作用。
    for (int a = 0; a < 4; ++a) {
        scale = -pressure * values[a];
        for (int i = 0; i < 3; ++i) {
            forces[a][i] += scale * area[i];
        }
    }
}

void C3D8R::getExtForce(const DistributedLoad& load, const std::string& face,
                        double magnitude, bool nlgeom) const {
    int index; // 加载面的局部下标
    std::array<Node*, 4> nodes; // 按面外法向顺序排列的四个节点
    std::array<std::array<double, 3>, 4> coords, forces{}; // 面节点坐标和一致节点力

    index = pressureFace(load, face);
    if (!topologyBound() || numNodes() != kNumNodes) {
        throw std::runtime_error("C3D8R pressure requires eight bound nodes");
    }
    if (!std::isfinite(magnitude)) {
        throw std::runtime_error("C3D8R pressure magnitude is non-finite");
    }

    for (int a = 0; a < 4; ++a) {
        nodes[a] = node(faceNodes[index][a]);
        coords[a] = {nodes[a]->x(), nodes[a]->y(), nodes[a]->z()};
        if (nlgeom) {
            // 大变形下用当前面计算法向和面积，使压力随构形更新。
            for (int i = 0; i < 3; ++i) {
                coords[a][i] += nodes[a]->dof(i);
            }
        }
    }
    for (double xi : {-gauss, gauss}) {
        for (double eta : {-gauss, gauss}) {
            addPressurePoint(coords, xi, eta, magnitude, forces);
        }
    }
    for (int a = 0; a < 4; ++a) {
        for (int i = 0; i < 3; ++i) {
            nodes[a]->addExtForce(i, forces[a][i]);
        }
    }
}

std::optional<std::array<std::array<double, 3>, 3>> C3D8R::globalStress(int point) const {
    const MaterialPointState* state; // 请求的材料积分点状态
    std::array<std::array<double, 3>, 3> stress; // 全局坐标系中的对称柯西应力张量

    state = point == 0 ? integrationPoint(0) : nullptr;
    if (!state) {
        return std::nullopt;
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            stress[i][j] = state->stress(stressSlot[i][j]);
        }
    }
    return stress;
}

} // namespace DGFEM
