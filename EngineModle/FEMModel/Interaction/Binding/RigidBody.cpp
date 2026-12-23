#include "RigidBody.h"
#include "EngineModle/FEMModel/FemModle.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

namespace DGFEM {
namespace {
std::array<double,3> xyz(const Node& n) {
    return {n.x(),n.y(),n.z()};
}

std::array<double,3> cross(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

double dot(const std::array<double,3>& a, const std::array<double,3>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

// 参考点的转角由 Node 的四元数左乘更新。由同一姿态生成列基，避免两套姿态漂移。
std::array<std::array<double,3>,3> axes(const Node& n, bool delta = false) {
    std::array<std::array<double,3>,3> axes{};
    std::array<double,3> r, e{}, s, t;
    double angle, a, b;
    r = {n.rot(0),n.rot(1),n.rot(2)};
    angle = std::sqrt(dot(r,r));
    a = angle<1.e-8 ? 1. : std::sin(angle)/angle;
    b = angle<1.e-8 ? .5 : 2.*std::pow(std::sin(.5*angle)/angle,2);
    for (int i=0; i<3; ++i) {
        e[i] = 1.;
        s = cross(r,e);
        t = cross(r,s);
        // 单独构造 R−I，避免微小转角下 1−cosθ 的有效数字损失。
        for (int j=0; j<3; ++j) axes[i][j] = (delta ? 0. : e[j])+a*s[j]+b*t[j];
        e[i] = 0.;
    }
    return axes;
}

std::array<double,3> rotate(const std::array<std::array<double,3>,3>& cols,
                            const std::array<double,3>& x) {
    std::array<double,3> y{};
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j) y[i] += cols[j][i]*x[j];
    return y;
}
}

void RigidMass::add(double dm, const std::array<double,3>& x) {
    std::array<double,3> dx;
    double sum, w;
    sum = mass_+dm;
    if (!(dm>0.) || !std::isfinite(sum)) throw std::runtime_error("invalid rigid mass or Jacobian");
    w = dm/sum;
    for (int i=0; i<3; ++i) {
        dx[i] = x[i]-mean_[i];
        if (!std::isfinite(dx[i])) throw std::runtime_error("invalid rigid mass point");
        mean_[i] += w*dx[i];
    }
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j) cov_[i][j] += w*mass_*dx[i]*dx[j];
    mass_ = sum;
}

std::array<std::array<double,3>,3> RigidMass::inertia() const {
    std::array<std::array<double,3>,3> tensor;
    for (int i=0; i<3; ++i) {
        for (int j=0; j<3; ++j) tensor[i][j] = -cov_[i][j];
        tensor[i][i] = cov_[(i+1)%3][(i+1)%3]+cov_[(i+2)%3][(i+2)%3];
    }
    return tensor;
}

RigidBody::RigidBody(Node& ref, const std::vector<const Element*>& elems)
    : ref_(&ref), elems_(elems) {
    std::unordered_set<Node*> seen;
    if (!ref.meshActive() || ref.hanging() || elems.empty())
        throw std::invalid_argument("rigid body requires active reference and elements");
    for (const Element* el : elems_) {
        if (!el->meshActive() || !el->topologyBound())
            throw std::invalid_argument("invalid rigid element topology");
        for (Node* nd : el->nodes()) {
            if (!nd->meshActive() || nd->hanging())
                throw std::invalid_argument("inactive or hanging rigid node");
            if (nd==ref_ || !seen.insert(nd).second) continue;
            nodes_.push_back(nd);
            offset_.push_back({nd->x()-ref.x(),nd->y()-ref.y(),nd->z()-ref.z()});
        }
    }
}

// 在初温设置后积分。对刚体节点不再另外分配机械集中质量。
void RigidBody::initMass(const DofManager& dofs) {
    RigidMass props;
    lump_.clear();
    // 复用实体单元的集中质量。三个平动分量共用一份质量，温度不贡献惯量。
    for (const Element* el : elems_) {
        const auto& entries = dofs.layout(*el).entries;
        const auto terms = el->massTerms();
        const auto count = terms.size();
        if (count!=entries.size()) throw std::runtime_error("invalid rigid mass layout");
        for (std::size_t i=0; i<count; ++i) {
            const auto& item = entries[i];
            if (item.component==0) {
                const Node* nd = el->nodes().at(item.nodeIndex);
                props.add(terms[i],xyz(*nd));
                lump_[nd] += terms[i];
            } else if (item.component>=Node::kNDofTrans && item.component!=Node::kDofTemperature)
                throw std::runtime_error("unsupported rigid element DOF: "+el->type());
        }
    }
    if (!(props.mass()>0.)) throw std::runtime_error("empty rigid mass");
    props_ = props;
}

std::array<double,3> RigidBody::arm() const {
    std::array<double,3> r, x;
    r = props_.center();
    x = xyz(*ref_);
    for (int i=0; i<3; ++i) r[i] -= x[i];
    return rotate(axes(*ref_),r);
}

std::array<double,3> RigidBody::center() const {
    std::array<double,3> x, r;
    x = ref_->currentCoords();
    r = arm();
    for (int i=0; i<3; ++i) x[i] += r[i];
    return x;
}

std::array<std::array<double,3>,3> RigidBody::inertia() const {
    std::array<std::array<double,3>,3> rot, ref, cur{};
    rot = axes(*ref_);
    ref = props_.inertia();
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            for (int a=0; a<3; ++a)
                for (int b=0; b<3; ++b) cur[i][j] += rot[a][i]*ref[a][b]*rot[b][j];
    // rot 按列存储，空间惯量为 R I₀ Rᵀ。
    return cur;
}

void RigidBody::move(double dt) {
    std::array<std::array<double,3>,3> delta;
    std::array<double,3> dr;
    if (!(dt>0.) || !std::isfinite(dt)) throw std::invalid_argument("invalid rigid time increment");
    delta = axes(*ref_,true);
    const auto count = nodes_.size();
    for (std::size_t a=0; a<count; ++a) {
        Node& nd = *nodes_[a];
        dr = rotate(delta,offset_[a]);
        for (int i=0; i<3; ++i) {
            const double u = ref_->disp(i)+dr[i];
            // 接触使用与本次位置增量严格一致的半步速度。
            nd.setVelHalf(i,(u-nd.disp(i))/dt);
            nd.setMechDisp(i,u);
        }
    }
}

void RigidBody::sync(double halfDt) {
    std::array<std::array<double,3>,3> rot;
    std::array<double,3> w, alpha, r, v, a, normal;
    rot = axes(*ref_);
    w = {ref_->angVel(0),ref_->angVel(1),ref_->angVel(2)};
    alpha = {ref_->angAccel(0),ref_->angAccel(1),ref_->angAccel(2)};
    const auto count = nodes_.size();
    for (std::size_t j=0; j<count; ++j) {
        Node& nd = *nodes_[j];
        r = rotate(rot,offset_[j]);
        v = cross(w,r);
        a = cross(alpha,r);
        normal = cross(w,v);
        for (int i=0; i<3; ++i) {
            nd.setAccel(i,ref_->accel(i)+a[i]+normal[i]);
            // 初始速度用刚体关系，随后按与自由节点相同的中心差分恢复整步速度。
            if (halfDt==0.) nd.setVelHalf(i,ref_->vel(i)+v[i]);
            nd.setVel(i,nd.velHalf(i)+halfDt*nd.accel(i));
        }
    }
}

void RigidBody::sumLoads() {
    std::array<double,3> f, r, m;
    const auto rot = axes(*ref_);
    for (int i=0; i<6; ++i) load_[i] = ref_->dofForce(i);
    const auto count = nodes_.size();
    for (std::size_t a=0; a<count; ++a) {
        const Node& nd = *nodes_[a];
        r = rotate(rot,offset_[a]);
        for (int i=0; i<3; ++i) f[i] = nd.dofForce(i);
        m = cross(r,f);
        for (int i=0; i<3; ++i) {
            load_[i] += f[i];
            load_[3+i] += m[i]+nd.dofForce(3+i);
        }
    }
}

namespace {
// 在参考点写牛顿-欧拉方程。给定平动、角加速度，返回所需合力、合力矩。
// r 从参考点指向质心，inertia 为当前质心惯量。
std::array<double,6> wrench(double mass, const std::array<double,3>& r,
                            const std::array<std::array<double,3>,3>& inertia,
                            const std::array<double,3>& w, const std::array<double,6>& acc,
                            bool withGyro = true) {
    std::array<double,3> f, alpha, a, normal, arm, gyro, m;
    alpha = {acc[3],acc[4],acc[5]};
    a = cross(alpha,r);
    normal = cross(w,cross(w,r));
    for (int i=0; i<3; ++i) f[i] = mass*(acc[i]+a[i]+normal[i]);
    arm = cross(r,f);
    gyro.fill(0.);
    if (withGyro) gyro = cross(w,rotate(inertia,w));
    m = rotate(inertia,alpha);
    for (int i=0; i<3; ++i) m[i] += arm[i]+gyro[i];
    return {f[0],f[1],f[2],m[0],m[1],m[2]};
}

// 已知分量预先消元，剩余正定质量子块按 Cholesky 分解，可混合施加各分量约束。
void solveFree(std::array<std::array<double,6>,6> mat, const std::array<bool,6>& fixed,
               std::array<double,6>& rhs) {
    for (int i=0; i<6; ++i) {
        if (fixed[i]) continue;
        for (int j=0; j<=i; ++j) {
            if (fixed[j]) continue;
            double v = mat[i][j];
            for (int k=0; k<j; ++k) {
                if (!fixed[k]) v -= mat[i][k]*mat[j][k];
            }
            if (j==i) {
                if (!(v>0.) || !std::isfinite(v)) throw std::runtime_error("singular rigid inertia");
                mat[i][i] = std::sqrt(v);
            } else {
                mat[i][j] = v/mat[j][j];
                rhs[i] -= mat[i][j]*rhs[j];
            }
        }
        rhs[i] /= mat[i][i];
    }
    for (int i=5; i>=0; --i) {
        if (fixed[i]) continue;
        for (int j=i+1; j<6; ++j) {
            if (!fixed[j]) rhs[i] -= mat[j][i]*rhs[j];
        }
        rhs[i] /= mat[i][i];
    }
}
}

void RigidBody::dynamics(const FemModle& model, double halfDt) {
    std::array<bool,6> fixed;
    std::array<std::array<double,6>,6> mat{};
    std::array<double,6> known{}, unit{}, col, acc{}, bias, total, field;
    std::array<double,3> w, next;
    const auto r = arm();
    const auto tensor = inertia();
    sumLoads();
    for (int i=0; i<6; ++i) {
        fixed[i] = model.nodeBC(ref_->solveDof(i)-1)!=nullptr;
        if (fixed[i]) {
            known[i] = ref_->accel(i);
            continue;
        }
        unit[i] = 1.;
        col = wrench(mass(),r,tensor,{},unit);
        unit[i] = 0.;
        for (int j=0; j<6; ++j) mat[j][i] = col[j];
    }
    // 只在本刚体内校正自由角速度对向心项和陀螺项的反馈。
    w = {ref_->angVel(0),ref_->angVel(1),ref_->angVel(2)};
    for (int iter=0; ; ++iter) {
        bias = wrench(mass(),r,tensor,w,known);
        for (int i=0; i<6; ++i) acc[i] = fixed[i] ? known[i] : load_[i]-bias[i];
        solveFree(mat,fixed,acc);
        next = w;
        if (halfDt>0.) {
            for (int i=0; i<3; ++i) {
                if (!fixed[i+3]) next[i] = ref_->angVelHalf(i)+halfDt*acc[i+3];
            }
        }
        double err = 0.;
        for (int i=0; i<3; ++i) err = std::max(err,std::abs(next[i]-w[i]));
        w = next;
        if (err<=1.e-13*(1.+std::sqrt(dot(w,w)))) break;
        if (iter>=30) throw std::runtime_error("rigid spin correction failed, reduce increment");
    }
    total = wrench(mass(),r,tensor,w,acc);
    // E16、E23、E26 的独立对照表明，显式场输出采用自由转动的预测半步
    // 角速度，并单列惯性力矩 Iα，不含 ω×Iω。仅用于输出，不反馈给运动方程。
    next = w;
    for (int i=0; i<3; ++i) {
        if (!fixed[i+3]) next[i] += halfDt*acc[i+3];
    }
    field = wrench(mass(),r,tensor,next,acc,false);
    for (int i=0; i<6; ++i) {
        if (!std::isfinite(acc[i]) || !std::isfinite(total[i]) ||
            !std::isfinite(field[i]) || !std::isfinite(load_[i]))
            throw std::runtime_error("invalid rigid body dynamics");
        react_[i] = fixed[i] ? total[i]-load_[i] : 0.;
        fieldRF_[i] = fixed[i] ? field[i]-load_[i] : 0.;
        ref_->setAccel(i,acc[i]);
        if (halfDt>0. && !fixed[i]) ref_->setVel(i,ref_->velHalf(i)+halfDt*acc[i]);
    }
    sync(halfDt);
}

double RigidBody::kinetic(const std::vector<double>* vel) const {
    std::array<double,6> state;
    std::array<double,3> v, w;
    state = ref_->velArray();
    if (vel) {
        for (int i=0; i<6; ++i) state[i] = vel->at(ref_->solveDof(i)-1);
    }
    w = {state[3],state[4],state[5]};
    v = cross(w,arm());
    for (int i=0; i<3; ++i) v[i] += state[i];
    return .5*(mass()*dot(v,v)+dot(w,rotate(inertia(),w)));
}
} // namespace DGFEM
