#include "ContactManager.h"
#include "Core/Element.h"
#include "Core/Node.h"
#include "Core/Section.h"
#include "Reader/Abaqus_Reader.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace DGFEM {
namespace {
std::array<double,3> diff(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}

double dot(const std::array<double,3>& a, const std::array<double,3>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

std::array<double,3> cross(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
}

ContactDomain& ContactManager::create() {
    domains_.push_back(std::make_unique<ContactDomain>());
    return *domains_.back();
}

double ContactManager::assemble() {
    // 各域的频率平方上界相加，覆盖同一节点受到多个接触对作用的情况。
    double sum = 0.;
    for (const auto& domain : domains_) sum += domain->assemble();
    return sum;
}

std::vector<const ContactDomain*> ContactManager::select(const std::string& name) const {
    std::vector<const ContactDomain*> result;
    for (const auto& domain : domains_) {
        if (name.empty() || Abaqus_Reader::labelKey(name)==Abaqus_Reader::labelKey(domain->name()))
            result.push_back(domain.get());
    }
    if (result.empty()) throw std::runtime_error("unknown contact output CPSET: "+name);
    return result;
}

void ContactDomain::add(const Element& elem, const std::string& label, Role role) {
    if (!elem.meshActive()) return;
    const bool main = role == Role::Main;
    const Section* sec = elem.section();
    if (!elem.topologyBound() || !sec || !sec->material())
        throw std::runtime_error("contact requires bound topology, section and material");
    const auto geom = elem.contactFace(label);
    Face face{};
    face.side = geom.side;
    face.count = geom.count;
    face.radius = geom.reach;
    face.solid = geom.solid;
    face.pad = (geom.solid || geom.reach==0.) ? .5*geom.scale : 0.;
    // 以 E 乘单元提供的长度估计罚刚度。0.1 为 DGFEM 的经验系数。
    face.stiff = .1*sec->material()->young()*geom.scale;
    if (!(face.radius>=0. && face.stiff>0. && (face.count==3 || face.count==4)) || !std::isfinite(face.stiff) || !std::isfinite(face.radius))
        throw std::runtime_error("invalid contact thickness or stiffness");
    for (int i=0; i<face.count; ++i) {
        Node* node = geom.nodes[i];
        if (!node || !node->meshActive()) throw std::runtime_error("inactive contact face node");
        Point& p = points_[node];
        if (main) {
            if (p.slave) throw std::runtime_error("contact surfaces share nodes");
            p.main = true;
        } else {
            if (p.main) throw std::runtime_error("contact surfaces share nodes");
            if (!p.slave) {
                probes_.push_back(&p);
                p.radius = face.radius;
                p.stiff = face.stiff;
                p.slave = true;
            } else {
                p.radius = std::min(p.radius,face.radius);
                p.stiff = std::min(p.stiff,face.stiff);
            }
        }
        p.node = node;
        face.pts[i] = &p;
    }
    (main ? main_ : slave_).push_back(face);
}

void ContactDomain::prepare(const std::string& name) {
    if (main_.empty() || slave_.empty()) throw std::runtime_error("empty active contact surface");
    name_ = name;
    boxes_.resize(2*main_.size());
}

// 三角形用两条边，四边形用两条对角线。节点均分当前面片面积。
void ContactDomain::update(Face& f) {
    for (int i=0; i<f.count; ++i) f.pos[i] = f.pts[i]->node->currentCoords();
    const auto n = f.count==3 ? cross(diff(f.pos[1],f.pos[0]),diff(f.pos[2],f.pos[0]))
                              : cross(diff(f.pos[2],f.pos[0]),diff(f.pos[3],f.pos[1]));
    const double area = .5*std::sqrt(dot(n,n));
    if (!(area>0.) || !std::isfinite(area)) throw std::runtime_error("degenerate contact facet");
    for (int i=0; i<f.count; ++i) {
        Point* p = f.pts[i];
        p->area += area/f.count;
        for (int j=0; j<3; ++j) p->normal[j] += f.side*n[j];
    }
}

// 三角形使用重心坐标，双线性四边形在 [0,1]² 内迭代投影。
void ContactDomain::project(const Face& f, const Point& pt, Hit& hit) {
    const auto& x = f.pos;
    const auto r = diff(pt.node->currentCoords(),x[0]);
    const auto a = diff(x[1],x[0]);
    const auto b = diff(x[f.count-1],x[0]);
    double u = .5, v = .5;
    std::array<double,3> du, dv, gap;
    if (f.count==3) {
        // 先投影到三角形平面，落在外部时分别比较三条有限边的最近点。
        du = a;
        dv = b;
        const double aa=dot(a,a), ab=dot(a,b), bb=dot(b,b);
        const double det = aa*bb-ab*ab;
        if (!(det>1.e-14*aa*bb)) throw std::runtime_error("singular triangle");
        u = (dot(a,r)*bb-dot(b,r)*ab)/det;
        v = (dot(b,r)*aa-dot(a,r)*ab)/det;
        if (u<0. || v<0. || u+v>1.) {
            double best = std::numeric_limits<double>::infinity();
            for (int i=0; i<3; ++i) {
                const auto edge = diff(x[(i+1)%3],x[i]);
                auto d = diff(pt.node->currentCoords(),x[i]);
                const double t = std::clamp(dot(d,edge)/dot(edge,edge),0.,1.);
                for (int j=0; j<3; ++j) d[j] -= t*edge[j];
                if (dot(d,d)>=best) continue;
                best = dot(d,d);
                u = i==0 ? t : (i==1 ? 1.-t : 0.);
                v = i==1 ? t : (i==2 ? 1.-t : 0.);
            }
        }
        for (int j=0; j<3; ++j) gap[j] = r[j]-u*a[j]-v*b[j];
    } else {
        const auto c = diff(diff(x[2],x[3]),a);
        for (int k=0; k<12; ++k) {
            for (int j=0; j<3; ++j) {
                du[j] = a[j]+v*c[j];
                dv[j] = b[j]+u*c[j];
                gap[j] = r[j]-u*du[j]-v*b[j];
            }
            const double aa=dot(du,du), bb=dot(dv,dv), ab=dot(du,dv);
            const double det = aa*bb-ab*ab;
            if (!(det>1.e-14*aa*bb)) throw std::runtime_error("singular contact projection");
            const double g=dot(du,gap), h=dot(dv,gap);
            double s = (g*bb-h*ab)/det, t = (h*aa-g*ab)/det;
            if (u+s<0. || u+s>1.) {
                s = std::clamp(u+s,0.,1.)-u;
                t = (h-s*ab)/bb;
            }
            if (v+t<0. || v+t>1.) {
                t = std::clamp(v+t,0.,1.)-v;
                s = std::clamp(u+(g-t*ab)/aa,0.,1.)-u;
            }
            if (std::abs(s)+std::abs(t)<1.e-10) break;
            u += s;
            v += t;
            if (k==11) throw std::runtime_error("contact projection did not converge");
        }
    }
    const double d2 = dot(gap,gap);
    const double range = pt.radius+f.radius;
    if (d2>=hit.dist) return;
    const auto n = cross(du,dv);
    if (f.side*dot(n,pt.normal)>=0.) return;
    const double signedGap = f.side*dot(n,gap)/std::sqrt(dot(n,n));
    const double d = std::sqrt(d2);
    if (signedGap<=0. && (f.solid || range==0.)) {
        // 零厚度实体只有穿入后才产生反力。排除主面边界外的切向投影。
        if (d2-signedGap*signedGap>1.e-14*dot(a,a) || signedGap>=range) return;
        hit.depth = range-signedGap;
        for (int j=0; j<3; ++j) hit.normal[j] = f.side*n[j]/std::sqrt(dot(n,n));
    } else {
        if (d2>=range*range) return;
        if (signedGap<=0.) throw std::runtime_error("contact node crossed main midsurface");
        hit.depth = range-d;
        for (int j=0; j<3; ++j) hit.normal[j] = gap[j]/d;
    }
    hit.face = &f;
    hit.dist = d2;
    if (f.count==3) hit.shape = {1.-u-v,u,v,0.};
    else hit.shape = {(1-u)*(1-v),u*(1-v),u*v,(1-u)*v};
}

void ContactDomain::search(std::size_t id, const Point& pt, Hit& hit) const {
    const auto& box = boxes_[id];
    const auto x = pt.node->currentCoords();
    for (int j=0; j<3; ++j)
        if (x[j]<box.lo[j]-pt.radius || x[j]>box.hi[j]+pt.radius) return;
    if (id>=main_.size()) {
        project(main_[id-main_.size()],pt,hit);
        return;
    }
    search(2*id,pt,hit);
    search(2*id+1,pt,hit);
}

double ContactDomain::assemble() {
    for (auto& item : points_) {
        Point& p = item.second;
        p.normal = p.force = {};
        p.area = p.load = p.row = 0.;
    }
    for (Face& f : slave_) update(f);
    // 叶节点按主面单元顺序存放。只刷新当前包围盒，复用树和节点索引。
    const auto count = main_.size();
    for (std::size_t i=0; i<count; ++i) {
        Face& f = main_[i];
        update(f);
        Box& box = boxes_[count+i];
        for (int j=0; j<3; ++j) {
            double lo=f.pos[0][j], hi=lo;
            for (int a=1; a<f.count; ++a) {
                lo = std::min(lo,f.pos[a][j]);
                hi = std::max(hi,f.pos[a][j]);
            }
            box.lo[j] = lo-f.radius-f.pad;
            box.hi[j] = hi+f.radius+f.pad;
        }
    }
    for (std::size_t i=count-1; i>0; --i) {
        for (int j=0; j<3; ++j) {
            boxes_[i].lo[j] = std::min(boxes_[2*i].lo[j],boxes_[2*i+1].lo[j]);
            boxes_[i].hi[j] = std::max(boxes_[2*i].hi[j],boxes_[2*i+1].hi[j]);
        }
    }
    for (Point* p : probes_) {
        Hit hit;
        hit.dist = std::numeric_limits<double>::infinity();
        search(1,*p,hit);
        if (!hit.face) continue;
        const double k = std::min(p->stiff,hit.face->stiff);
        p->load = k*hit.depth;
        p->row += 2.*k;
        for (int j=0; j<3; ++j) p->force[j] = p->load*hit.normal[j];
        for (int i=0; i<hit.face->count; ++i) {
            Point* q = hit.face->pts[i];
            const double w = hit.shape[i];
            q->row += 2.*k*w;
            q->load += w*p->load;
            for (int j=0; j<3; ++j) q->force[j] -= w*p->force[j];
        }
    }
    // 法向罚弹簧的块行和上界。多从点命中同一主节点时累加刚度。
    double freq2 = 0.;
    for (auto& item : points_) {
        Point& p = item.second;
        if (p.row==0.) continue;
        for (int j=0; j<3; ++j) {
            const double mass = p.node->dofMass(j);
            if (!(mass>0.)) throw std::runtime_error("contact requires positive nodal mass");
            freq2 = std::max(freq2,p.row/mass);
            // 两侧接触力属于系统内力。求解器采用 Fext - Fint，避免计入外载功。
            p.node->addIntForce(j,-p.force[j]);
        }
    }
    return freq2;
}

std::array<double,3> ContactDomain::force(const Node* node) const {
    const auto it = points_.find(node);
    if (it==points_.end()) return {};
    return it->second.force;
}

double ContactDomain::pressure(const Node* node) const {
    const auto it = points_.find(node);
    if (it==points_.end() || it->second.area<=0.) return 0.;
    return it->second.load/it->second.area;
}
} // namespace DGFEM
