#include "C3D8RT.h"
#include "SolidHeat.h"
#include "Core/Step.h"
#include "Core/TimeControl.h"
#include "Core/BulkViscosity.h"
#include "Core/MaterialPointKinematics.h"

namespace DGFEM {
C3D8RT::C3D8RT(int id, const std::vector<int>& nodes)
    : C3D8R(id, nodes, "C3D8RT") {}

double C3D8RT::hourglassStiffness(const Geometry& geom, const Material& mat) const {
    // 规则砖的四个符号模态各有 8 个 ±1 分量。投影与回装共除以模态范数平方。
    // 取三向等效边长的平方，纯模态位移下以单元沙漏功核对该刚度近似。
    const auto props = mat.elasticAt(newTemp_);
    const double shear = props[0]/(2.*(1.+props[1]));
    const double len = characteristicLength(geom);
    return .1*shear*geom.volume/(kNumNodes*len*len);
}

double C3D8RT::viscLength(const Geometry& geom) const {
    // 与机械稳定步长共用膨胀波传播长度。
    return 1./std::sqrt(2.*gradNorm(geom));
}

void C3D8RT::relaxModes(const MaterialPointKinematics& kin,
                       std::array<std::array<double,3>,4>& ampl) const {
    // 零时长只读取已接受的力。重复热力评估始终从同一增量起点出发。
    if (kin.totalTime==0.) {
        force_ = nextForce_ = {};
        relax_ = nextRelax_ = {};
        hgTime_ = 0.;
    }
    if (kin.dt<=0.) {
        for (int m=0; m<4; ++m)
            for (int i=0; i<3; ++i)
                ampl[m][i] = .1*nextForce_[m][i]+.9*nextRelax_[m][i];
        return;
    }
    if (kin.totalTime>hgTime_) {
        force_ = nextForce_;
        relax_ = nextRelax_;
        hgTime_ = kin.totalTime;
    }

    // 纯模态试验辨识的单指数核，尺度为增量数。用速度梯度反对称部分
    // 输运步初空间力，增量力已在当前构形计算，不能再次旋转。
    static const double gain = -std::expm1(-.001)/.001;
    static const double decay = std::exp(-.001);
    const auto& grad = kin.velocityGradient;
    for (int m=0; m<4; ++m) {
        for (int i=0; i<3; ++i) {
            double q = force_[m][i]; // 未松弛模态力
            double z = relax_[m][i]; // 松弛分支历史力
            for (int j=0; j<3; ++j) {
                const double spin = .5*kin.dt*(grad[i][j]-grad[j][i]);
                q += spin*force_[m][j];
                z += spin*relax_[m][j];
            }
            nextForce_[m][i] = q+ampl[m][i];
            nextRelax_[m][i] = decay*z+gain*ampl[m][i];
            ampl[m][i] = .1*nextForce_[m][i]+.9*nextRelax_[m][i];
        }
    }
}

double C3D8RT::rawTimeInc(const Step& step, const TimeControl& clock) const {
    // 使用当前构形的体积平均梯度和物理密度，避免把上一次倍率再次乘入。
    const auto xyz = referenceCoordinates();
    const auto ref = integrateGeometry(xyz);
    const auto cur = integrateGeometry(currentCoordinates(xyz));
    const auto& mat = solidMaterial(section()->material());
    const double rho = refDensity(mat,ref)*ref.volume/cur.volume;
    const double dt = viscLength(cur)/waveSpeed(mat,rho);
    std::array<std::array<double,3>,kNumNodes> vel;
    for (int a=0; a<kNumNodes; ++a)
        for (int i=0; i<3; ++i)
            vel[a][i] = clock.usedDt()>0. ? node(a)->dofVelHalf(i) : node(a)->dofVel(i);
    const auto visc = step.bulkViscosity() ? *step.bulkViscosity() : BulkViscosity{};
    const double ratio = visc.dampingRatio(dt*volumeRate(cur,vel));
    return dt/(std::hypot(1.,ratio)+ratio);
}

double C3D8RT::getTimeInc(const Step& step, const TimeControl& clock, double* rawDt) const {
    const double dt = rawTimeInc(step,clock);
    if (rawDt) *rawDt = dt;
    return dt*std::sqrt(massScale());
}

ContactFace C3D8RT::contactFace(const std::string& label) const {
    ContactFace face = C3D8R::contactFace(label);
    if (rigid() || !section() || !section()->material()) return face;
    // 对正交砖，2 Σ|∇N|² 等于三条边长倒数的平方和。畸变砖使用体积平均梯度。
    const auto geom = integrateGeometry(referenceCoordinates());
    const auto& mat = *section()->material();
    double temp = 0.;
    for (int a=0; a<8; ++a) temp += geom.nodeVol[a]*node(a)->initTemp();
    temp /= geom.volume;
    const auto props = mat.elasticAt(temp);
    const double nu = props[1];
    const double pWaveMod = props[0]*(1.-nu)/((1.+nu)*(1.-2.*nu));
    face.rate2 = 2.*gradNorm(geom)*pWaveMod/mat.densityAt(temp);
    return face;
}

HeatTerms C3D8RT::heatTerms() const {
    std::array<std::array<double,3>,8> ref, cur, deriv; // 两构形与中心自然导数
    std::array<std::array<double,3>,3> basis{}; // 中心协变基
    std::array<std::array<double,8>,8> modes{}; // 高阶温度模态导热矩阵
    std::array<double,8> shape, gamma;
    std::array<double,3> normal, invSq; // 面积向量与正交方向逆长度平方
    Geometry initial, geom;
    double det, areaSq, weight; // 中心雅可比、面积平方、模态积分权重

    SolidHeat::validate(*this,8);
    ref = referenceCoordinates();
    cur = currentCoordinates(ref);
    initial = integrateGeometry(ref);
    geom = integrateGeometry(cur);
    shapeAt({0.,0.,0.},shape,deriv);
    for (int a=0; a<8; ++a)
        for (int i=0; i<3; ++i)
            for (int j=0; j<3; ++j)
                basis[i][j] += deriv[a][i]*(cur[a][j]-cur[0][j]);

    // 正交化后的三个长度为 |g1|、|g1×g2|/|g1|、detJ/|g1×g2|。
    normal = SolidHeat::cross(basis[0],basis[1]);
    det = SolidHeat::dot(normal,basis[2]);
    areaSq = SolidHeat::dot(normal,normal);
    if (!(det>0. && areaSq>0.)) throw std::runtime_error("invalid brick center Jacobian");
    invSq[0] = 1./SolidHeat::dot(basis[0],basis[0]);
    invSq[1] = 1./(areaSq*invSq[0]);
    invSq[2] = areaSq/(det*det);

    // 依次为 ξη、ηζ、ζξ、ξηζ。投影排除任意仿射温度场；
    // 模态幅值为 gamma·T/8，自然坐标平方的平均值为 1/3。
    for (int p=0; p<4; ++p) {
        gamma = hourglassMode(cur,geom,p);
        if (p<3) weight = (invSq[p]+invSq[(p+1)%3])/3.;
        else weight = (invSq[0]+invSq[1]+invSq[2])/9.;
        weight *= det/8.;
        for (int a=0; a<8; ++a)
            for (int b=0; b<8; ++b)
                modes[a][b] += weight*gamma[a]*gamma[b];
    }
    // 畸变后节点分摊体积会变化，单点积分的自然坐标始终是中心。
    return SolidHeat::integrate(*this,initial.nodeVol,geom.nodeVol,geom.volume,shape,geom.grad,
                                modes,viscLength(geom));
}

// 恒定体热源按当前节点体积装配。面热流沿双线性面用 2×2 高斯积分。
std::array<double,8> C3D8RT::heatLoad(const HeatLoad& load) const {
    std::array<double,8> input{};
    std::array<std::array<double,3>,8> cur;
    std::array<std::array<double,3>,4> face;
    std::array<int,4> ids;
    std::array<double,3> u, v, normal;
    constexpr double g = .57735026918962576451;
    constexpr int r[] = {-1,1,1,-1}, s[] = {-1,-1,1,1};
    double power;
    SolidHeat::validate(*this,8);
    cur = currentCoordinates(referenceCoordinates());
    if (load.face=="BF") {
        const auto geom = integrateGeometry(cur);
        for (int a=0; a<8; ++a) input[a] = load.value*geom.nodeVol[a];
        return input;
    }
    ids = faceIds(load.face);
    for (int a=0; a<4; ++a) face[a] = cur[ids[a]];
    for (double xi : {-g,g}) {
        for (double eta : {-g,g}) {
            u = v = {};
            for (int a=0; a<4; ++a) {
                for (int j=0; j<3; ++j) {
                    u[j] += .25*r[a]*(1.+s[a]*eta)*(face[a][j]-face[0][j]);
                    v[j] += .25*s[a]*(1.+r[a]*xi)*(face[a][j]-face[0][j]);
                }
            }
            normal = SolidHeat::cross(u,v);
            power = load.value*std::sqrt(SolidHeat::dot(normal,normal));
            for (int a=0; a<4; ++a)
                input[ids[a]] += .25*(1.+r[a]*xi)*(1.+s[a]*eta)*power;
        }
    }
    return input;
}
} // namespace DGFEM
