#include "C3D4T.h"
#include "SolidHeat.h"
#include "Core/BulkViscosity.h"
#include "Core/Step.h"
#include "Core/TimeControl.h"
#include "Core/MaterialPointKinematics.h"

namespace DGFEM {
C3D4T::C3D4T(int id, const std::vector<int>& nodes)
    : Solid3DElement(id, "C3D4T", nodes, 10, 1, false) {}

namespace {
// S1 到 S4 按外法向排列三角形，末列是对顶节点。
constexpr int tetFaces[4][4] = {{0,2,1,3},{0,1,3,2},{1,2,3,0},{2,0,3,1}};
// 线性四面体的协变基为从节点 0 出发的三条边，逆变基即后三个形函数梯度。
double tetVolume(const Element& elem, bool current,
                 std::array<std::array<double,3>,4>& grad, double back = 0.) {
    std::array<std::array<double,3>,3> edge;
    std::array<double,3> orig, end;
    double det;
    const Node* first = elem.node(0);
    orig = {first->x(),first->y(),first->z()};
    for (int a=0; a<3; ++a) {
        const Node* nd = elem.node(a+1);
        end = {nd->x(),nd->y(),nd->z()};
        for (int j=0; j<3; ++j) {
            edge[a][j] = end[j]-orig[j];
            if (current) edge[a][j] += nd->dof(j)-first->dof(j);
            if (back>0.) edge[a][j] -= back*(nd->dofVelHalf(j)-first->dofVelHalf(j));
        }
    }
    for (int a=0; a<3; ++a)
        grad[a+1] = SolidHeat::cross(edge[(a+1)%3],edge[(a+2)%3]);
    det = SolidHeat::dot(edge[0],grad[1]);
    if (!(det>0.) || !std::isfinite(det)) throw std::runtime_error("invalid tetrahedron Jacobian");
    for (int j=0; j<3; ++j) {
        for (int a=1; a<4; ++a) grad[a][j] /= det;
        grad[0][j] = -grad[1][j]-grad[2][j]-grad[3][j];
    }
    return det/6.;
}

// 由 H 阶段四面体对照试验辨识的梯度度量。体积黏性和稳定增量使用同一长度。
double waveLength(const std::array<std::array<double,3>,4>& grad) {
    using SolidHeat::dot;
    const double norm = 2.*dot(grad[1],grad[1])+5.*(dot(grad[2],grad[2])+dot(grad[3],grad[3]))
                      + 3.*(dot(grad[1],grad[2])+dot(grad[1],grad[3]));
    return 1./std::sqrt(norm);
}
}

HeatTerms C3D4T::heatTerms() const {
    std::array<std::array<double,3>,4> grad;
    std::array<double,4> refVol, curVol, shape;
    double vol;
    SolidHeat::validate(*this,4);
    refVol.fill(tetVolume(*this,false,grad)/4.);
    vol = tetVolume(*this,true,grad);
    curVol.fill(vol/4.);
    shape.fill(.25); // 线性四面体的重心形函数
    return SolidHeat::integrate(*this,refVol,curVol,vol,shape,grad,{},waveLength(grad));
}

std::vector<double> C3D4T::massTerms() const {
    std::array<std::array<double,3>,4> grad;
    std::vector<double> mass;
    const Material* mat;
    double t0, lump;
    SolidHeat::validate(*this,4);
    const auto& layout = massInputs(mat);
    t0 = 0.;
    for (const Node* nd : nodes()) t0 += .25*nd->initTemp();
    lump = mat->densityAt(t0)*tetVolume(*this,false,grad)/4.;
    if (!(lump>0.) || !std::isfinite(lump)) failMass("invalid tetrahedron mass");
    mass.reserve(layout.entries.size());
    for (const auto& entry : layout.entries)
        mass.push_back(entry.component==Node::kDofTemperature ? 0. : lump);
    return mass;
}
void C3D4T::initializeIntegrationPoints(const Material& mat) {
    std::array<std::array<double,3>,4> grad;
    MaterialPointState* point;
    double vol;
    vol = tetVolume(*this,false,grad);
    point = allocateIntegrationPoints(mat).front();
    point->setNaturalCoords(.25,.25,.25);
    point->setWeight(1./6.);
    point->setDetJ(6.*vol);
}

namespace {
constexpr int slot[3][3] = {{0,3,4},{3,1,5},{4,5,2}}; // 对称应力张量存储位置
}

std::optional<std::array<std::array<double,3>,3>> C3D4T::globalStress(int point) const {
    std::array<std::array<double,3>,3> stress;
    if (point!=0 || !integrationPoint(0)) return std::nullopt;
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j) stress[i][j] = integrationPoint(0)->stress(slot[i][j]);
    return stress;
}

// 冻结温度的三维材料更新。使用常梯度，不引入砖单元的四个沙漏模式。
void C3D4T::getIntForce(const Step& step, TimeControl* clock) const {
    std::array<std::array<double,3>,4> ref, cur, grad; // 参考、当前及速度梯度所用形函数导数
    MaterialPointKinematics kin;
    std::unique_ptr<MaterialPointState> trial;
    MaterialPointState* point;
    double vol, v0, vm, back, dv, dx, force, damp;
    if (!meshActive()) return;
    SolidHeat::validate(*this,4);
    const Material& mat = *section()->material();
    if (!clock || !step.nlgeom() || !integrationPointsValid() || !mat.supportsSolidStress())
        throw std::logic_error("C3D4T requires NLGEOM and a solid material point");
    point = integrationPoint(0);
    kin.coupled = hasHeat() && step.heat().explicitTD;
    kin.oldTemp = oldTemp_;
    kin.newTemp = newTemp_;
    kin.dt = clock->usedDt();
    kin.stepTime = clock->currentTime();
    kin.totalTime = clock->analysisTime();
    kin.nlgeom = true;
    back = section()->secondOrder() ? .5*kin.dt : 0.;
    v0 = tetVolume(*this,false,ref);
    vol = tetVolume(*this,true,cur);
    kin.volRatio = vol/v0;
    kin.endGrad = !section()->secondOrder();
    vm = tetVolume(*this,true,grad,back);
    for (int a=1; a<4; ++a) {
        const Node* nd = node(a);
        const Node* base = node(0);
        for (int i=0; i<3; ++i) {
            dv = kin.dt>0. ? nd->dofVelHalf(i)-base->dofVelHalf(i) : nd->dofVel(i)-base->dofVel(i);
            dx = nd->dof(i)-base->dof(i);
            for (int j=0; j<3; ++j) {
                kin.velocityGradient[i][j] += dv*grad[a][j];
                kin.deformationGradient[i][j] += dx*ref[a][j];
            }
        }
    }
    for (int i=0; i<3; ++i) {
        kin.deformationGradient[i][i] += 1.;
        for (int j=i; j<3; ++j) {
            const int c = slot[i][j];
            kin.strainRate[c] = kin.velocityGradient[i][j];
            if (i!=j) kin.strainRate[c] += kin.velocityGradient[j][i];
            kin.strainIncrement[c] = kin.dt*kin.strainRate[c];
        }
    }
    if (kin.dt>0.) {
        trial = point->makeTrial();
        mat.updateMatPointSolid(kin,*trial);
        trial->setDetJ(6.*vol);
    }
    const auto& state = trial ? *trial : *point;
    damp = 0.;
    if (step.bulkViscosity()) {
        double length, trace, rho, wave, nu;
        length = waveLength(grad);
        trace = kin.strainRate[0]+kin.strainRate[1]+kin.strainRate[2];
        double t0 = 0.;
        for (const Node* nd : nodes()) t0 += .25*nd->initTemp();
        rho = mat.densityAt(t0)*v0/vm;
        const auto props = mat.elasticAt(newTemp_);
        nu = props[1];
        wave = std::sqrt(props[0]*(1.-nu)/(rho*(1.+nu)*(1.-2.*nu)));
        const double ratio = step.bulkViscosity()->dampingRatio(length*trace/wave);
        damp = rho*wave*length*trace*ratio;
        // 每步零时长评估均用物理密度，推进时再按质量倍率修正体积黏性。
        if (kin.dt>0.) damp *= std::sqrt(massScale());
    }
    for (int a=0; a<4; ++a) {
        for (int i=0; i<3; ++i) {
            force = 0.;
            for (int j=0; j<3; ++j) force += state.stress(slot[i][j])*cur[a][j];
            node(a)->addIntForce(i,vol*force);
            node(a)->addDampForce(i,vol*damp*cur[a][i]);
        }
    }
    if (trial) point->commitTrial(*trial);
}

// S1..S4 与其对面顶点对应。线性三角面的三个节点平分入热。
std::array<double,8> C3D4T::heatLoad(const HeatLoad& load) const {
    std::array<std::array<double,3>,4> grad;
    std::array<double,8> input{};
    double vol, area;
    int opp;
    SolidHeat::validate(*this,4);
    vol = tetVolume(*this,true,grad);
    if (load.face=="BF") {
        for (int a=0; a<4; ++a) input[a] = load.value*vol/4.;
        return input;
    }
    if (load.face.size()!=2 || load.face[0]!='S' || load.face[1]<'1' || load.face[1]>'4')
        throw std::invalid_argument("expected a tetrahedron face S1..S4");
    opp = tetFaces[load.face[1]-'1'][3];
    area = 3.*vol*std::sqrt(SolidHeat::dot(grad[opp],grad[opp]));
    for (int a=0; a<4; ++a)
        if (a!=opp) input[a] = load.value*area/3.;
    return input;
}

ContactFace C3D4T::contactFace(const std::string& label) const {
    if (label.size()!=2 || label[0]!='S' || label[1]<'1' || label[1]>'4')
        return Element::contactFace(label);
    ContactFace face;
    std::array<std::array<double,3>,4> grad;
    const auto& ids = tetFaces[label[1]-'1'];
    const double vol = tetVolume(*this,false,grad);
    const auto& g = grad[ids[3]];
    face.scale = std::sqrt(3.*vol*std::sqrt(SolidHeat::dot(g,g)));
    if (!rigid() && section() && section()->material()) {
        const double dt = getTimeInc();
        face.rate2 = 1./(dt*dt);
    }
    face.count = 3;
    face.solid = true;
    for (int i=0; i<3; ++i) face.nodes[i] = node(ids[i]);
    return face;
}

double C3D4T::getTimeInc() const {
    std::array<std::array<double,3>,4> grad;
    double norm, v0, vol, rho, nu, wave, t0;
    SolidHeat::validate(*this,4);
    const Material& mat = *section()->material();
    v0 = tetVolume(*this,false,grad);
    vol = tetVolume(*this,true,grad);
    norm = t0 = 0.;
    for (int a=0; a<4; ++a) {
        norm += SolidHeat::dot(grad[a],grad[a]);
        t0 += node(a)->initTemp()/4.;
    }
    rho = mat.densityAt(t0)*v0/vol;
    const auto props = mat.elasticAt(newTemp_);
    nu = props[1];
    wave = std::sqrt(props[0]*(1.-nu)/(rho*(1.+nu)*(1.-2.*nu)));
    if (!std::isfinite(wave) || wave<=0.) throw std::runtime_error("invalid tetrahedron wave speed");
    // 线性四面体，最小集中质量为 rho*vol/4，与砖单元共用保守系数。
    return .6/(wave*std::sqrt(norm));
}

double C3D4T::rawTimeInc(const Step& step, const TimeControl& clock) const {
    std::array<std::array<double,3>,4> grad;
    const auto& mat = *section()->material();
    const double v0 = tetVolume(*this,false,grad);
    const double vol = tetVolume(*this,true,grad);
    double t0 = 0., rate = 0.;
    for (int a=0; a<4; ++a) {
        t0 += node(a)->initTemp()/4.;
        for (int i=0; i<3; ++i) {
            const double v = clock.usedDt()>0. ? node(a)->dofVelHalf(i) : node(a)->dofVel(i);
            rate += v*grad[a][i];
        }
    }
    const double rho = mat.densityAt(t0)*v0/vol;
    const auto props = mat.elasticAt(newTemp_);
    const double nu = props[1];
    const double wave = std::sqrt(props[0]*(1.-nu)/(rho*(1.+nu)*(1.-2.*nu)));
    const double dt = waveLength(grad)/wave;
    const auto visc = step.bulkViscosity() ? *step.bulkViscosity() : BulkViscosity{};
    const double ratio = visc.dampingRatio(dt*rate);
    return dt/(std::hypot(1.,ratio)+ratio);
}

double C3D4T::getTimeInc(const Step& step, const TimeControl& clock, double* rawDt) const {
    const double dt = rawTimeInc(step,clock);
    if (rawDt) *rawDt = dt;
    return dt*std::sqrt(massScale());
}
} // namespace DGFEM
