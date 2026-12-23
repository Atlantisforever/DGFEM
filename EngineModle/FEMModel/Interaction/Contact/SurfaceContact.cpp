#include "SurfaceContact.h"
#include "Core/Node.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace DGFEM {

void SurfaceContact::accept() {
    // 多次热力迭代只覆盖试算。仅收敛增量推进历史及累计耗散。
    old_.swap(trial_);
    ContactDomain::accept();
}

void SurfaceContact::stiffness(Sample& q, double visc) {
    const Face& s = *q.slave;
    const Face& m = *q.hit.face;
    const bool rigid = s.pts[0]->node->rigid() && !m.pts[0]->node->rigid();
    const Face& body = rigid ? m : s;
    const auto& shape = rigid ? q.hit.shape : q.shape;
    // 刚度、质量均先化为单位面积量，禁止用节点的完整影响面积代替实际重叠面积。
    double rho = 0., rate2 = 0., base = 0.;
    for (int i=0; i<body.count; ++i) {
        const Point& p = *body.pts[i];
        const double mass = nodeMass(*p.node,0);
        rho += shape[i]*mass/p.area;
        base += shape[i]*(p.physical>0. ? p.physical : mass)/p.area;
        rate2 += shape[i]*p.rate2;
    }
    // 0.1 E/L。L 取壳厚或实体参考面特征长度，独立于共享节点的面片数。
    const double hard = std::min(s.slope,m.slope);
    q.kn = law_.slope()>0. ? law_.slope() : hard;
    if (law_.hasFriction()) {
        const double f = std::hypot(1.,visc)+visc;
        q.kt = rate2>0. ? .6*base*rate2*f*f : hard;
        if (law_.tangent()>0.) q.kt = law_.tangent();
    }
    q.cn = 2.*law_.damp()*std::sqrt(rho*q.kn);
    q.ct = 2.*law_.damp()*law_.fraction()*std::sqrt(rho*q.kt);
    if (!(q.area>0. && rho>0. && q.kn>0.) || !std::isfinite(q.area+q.kn+q.kt+q.cn+q.ct))
        throw std::runtime_error("invalid surface contact stiffness or area");
}

void SurfaceContact::pressure(std::vector<Sample>& quad) const {
    for (auto& q : quad) {
        if (q.hit.depth>0.) q.press = law_.normalLoad(q.kn*q.hit.depth-q.cn*q.speed);
    }
}

void MortarContact::pressure(std::vector<Sample>& quad) const {
    struct Row {
        double area=0., gap=0., speed=0., kn=0., cn=0., press=0.;
    };
    // 对同一个从节点的全部相邻重叠分片求矩。正值表示压入，负间隙也参与投影。
    std::map<const Point*,Row> rows;
    for (const auto& q : quad) {
        for (int i=0; i<q.slave->count; ++i) {
            Row& r = rows[q.slave->pts[i]];
            const double w = q.area*q.shape[i];
            r.area += w;
            r.gap += w*q.hit.depth;
            r.speed += w*q.speed;
            r.kn += w*q.kn;
            r.cn += w*q.cn;
        }
    }
    for (auto& item : rows) {
        auto& r = item.second;
        if (r.area>0. && r.gap>0.)
            r.press = law_.normalLoad((r.kn*r.gap-r.cn*r.speed)/(r.area*r.area));
    }
    // 将节点乘子插值回同一批积分点。两侧作用力分别由 N_s 与 N_m 积分。
    for (auto& q : quad)
        for (int i=0; i<q.slave->count; ++i)
            q.press += q.shape[i]*rows.at(q.slave->pts[i]).press;
}

double SurfaceContact::interpolate(const Sample& q, std::array<double,3>& x, std::array<double,3>& vel) {
    const Face& s = *q.slave;
    double temp = 0.;
    x = {};
    vel = {};
    for (int i=0; i<s.count; ++i) {
        const auto& node = *s.pts[i]->node;
        temp += q.shape[i]*node.temp();
        for (int j=0; j<3; ++j) {
            x[j] += q.shape[i]*s.pos[i][j];
            vel[j] += q.shape[i]*node.dofVelHalf(j);
        }
    }
    return temp;
}

SurfaceContact::State SurfaceContact::scatter(const Sample& q, const State& prior, double dt) {
    const Face& s = *q.slave;
    const Face& m = *q.hit.face;
    Point pt;
    pt.load = weight_*q.area*q.press;
    if ((pt.load>0. || prior.kt>0.) && q.kt>0. && q.hit.depth>0.) {
        pt.spring = prior.slip;
        pt.oldN = prior.normal;
        pt.oldKt = prior.kt*q.area;
        std::array<double,3> x{}, vel{};
        const double temp = interpolate(q,x,vel);
        friction(pt,q.hit,dt,q.kt*q.area,q.ct*q.area,x,vel,temp);
    }

    // 对正形函数，行和的上界由两侧的单位分解给出，阻尼使用单位面积的最小质量。
    double rho = std::numeric_limits<double>::max();
    for (const Face* face : {&s,&m})
        for (int i=0; i<face->count; ++i) {
            const Point& p = *face->pts[i];
            if (!p.driven) rho = std::min(rho,nodeMass(*p.node,0)/p.area);
        }
    const double k = weight_*(q.kn+q.kt);
    const double ratio = weight_*(q.cn+q.ct)/std::sqrt(2.*rho*k);
    const double factor = std::hypot(1.,ratio)+ratio;
    const double row = 2.*q.area*k*factor*factor;
    if (!std::isfinite(row+pt.load)) throw std::runtime_error("invalid surface contact contribution");
    for (int side=0; side<2; ++side) {
        const Face& face = side==0 ? s : m;
        const auto& shape = side==0 ? q.shape : q.hit.shape;
        for (int i=0; i<face.count; ++i) {
            Point& p = *face.pts[i];
            const double w = side==0 ? shape[i] : -shape[i];
            p.row += shape[i]*row;
            p.load += shape[i]*pt.load;
            // 主面的热量已在 friction 按投影形函数装配，此处只分发从面积分点的份额。
            if (side==0) p.heat += shape[i]*pt.heat;
            if (pt.load>0. || (q.hit.depth>0. && law_.slope()>0.)) face.closed[i] += shape[i]*q.area;
            for (int j=0; j<3; ++j) {
                p.force[j] += w*pt.load*q.hit.normal[j];
                p.shear[j] += w*pt.shear[j];
            }
        }
    }
    // Mortar 节点法向阻尼由整个重叠区积分。接续步要保留开口侧采样速度，
    // 否则零时长重算会改变原来的加权速度。切向弹簧仍只在闭合时保留。
    return {pt.trial,pt.newN,pt.newKt/q.area,q.speed};
}

void SurfaceContact::integrate(double dt, double visc) {
    quad_.clear();
    trial_.resize(slave_.size());
    for (std::size_t id=0; id<slave_.size(); ++id) {
        trial_[id].patches.clear();
        const auto& s = slave_[id];
        Box box{s.pos[0],s.pos[0]};
        for (int j=0; j<3; ++j) {
            for (int i=1; i<s.count; ++i) {
                box.lo[j] = std::min(box.lo[j],s.pos[i][j]);
                box.hi[j] = std::max(box.hi[j],s.pos[i][j]);
            }
            box.lo[j] -= s.radius;
            box.hi[j] += s.radius;
        }
        visit(1,box,id);
    }
    for (auto& q : quad_) {
        stiffness(q,visc);
        if (q.cn==0.) continue;
        if (dt==0.) {
            q.speed = history(q.slave-slave_.data(),q).speed;
            continue;
        }
        std::array<double,3> x{}, vel{};
        interpolate(q,x,vel);
        q.speed = normalRate(q.hit,dt,x,vel);
    }
    pressure(quad_);
    std::size_t index = 0;
    for (std::size_t id=0; id<trial_.size(); ++id)
        for (Patch& patch : trial_[id].patches)
            for (State& next : patch.state) {
                const auto& q = quad_.at(index++);
                const auto prior = q.kt>0. ? history(id,q) : State{};
                next = scatter(q,prior,dt);
            }
}
} // namespace DGFEM
