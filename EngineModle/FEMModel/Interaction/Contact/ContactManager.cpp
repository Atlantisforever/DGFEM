#include "ContactManager.h"
#include "SurfaceContact.h"
#include "../Binding/RigidBody.h"
#include "../../FemModle.h"
#include "Core/Element.h"
#include "Core/Node.h"
#include "Core/Section.h"
#include "Core/ThermalInput.h"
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

void unit(std::array<double,3>& x) {
    const double len = std::sqrt(dot(x,x));
    if (!(len>0.)) throw std::runtime_error("degenerate contact tangent");
    for (double& v : x) v /= len;
}

// 用投影点的随动正交基表达弹簧与相对位移，消去两面的共同刚体转动。
std::array<std::array<double,3>,3> basis(std::array<double,3> u,
                                         const std::array<double,3>& v) {
    auto n = cross(u,v);
    unit(n);
    unit(u);
    return {u,cross(n,u),n};
}

std::array<double,3> transport(const std::array<double,3>& x,
                                const std::array<std::array<double,3>,3>& from,
                                const std::array<std::array<double,3>,3>& to) {
    std::array<double,3> y{};
    for (int i=0; i<3; ++i) {
        const double value = dot(x,from[i]);
        for (int j=0; j<3; ++j) y[j] += value*to[i][j];
    }
    return y;
}
}

double ContactDomain::nodeMass(const Node& nd, int comp) {
    const auto* body = nd.rigid();
    const double m = body ? body->contactMass(nd) : nd.dofMass(comp);
    if (!(m>0.)) throw std::runtime_error("contact requires positive nodal mass");
    return m;
}

ContactDomain& ContactManager::create(const std::string& type) {
    if (type=="NODE TO SURFACE") domains_.push_back(std::make_unique<ContactDomain>());
    else if (type=="SURFACE TO SURFACE") domains_.push_back(std::make_unique<SurfaceContact>());
    else if (type=="MORTAR") domains_.push_back(std::make_unique<MortarContact>());
    else throw std::runtime_error("unsupported *CONTACT PAIR TYPE: "+type);
    return *domains_.back();
}

void ContactManager::syncMass(const FemModle& model, const std::vector<double>& mass) {
    for (auto& domain : domains_) domain->syncMass(model,mass);
}

void ContactDomain::syncMass(const FemModle& model, const std::vector<double>& mass) {
    for (auto& item : points_) {
        auto& p = item.second;
        p.driven = false;
        if (const auto* body = p.node->rigid()) {
            p.driven = true;
            for (int i=0; i<6; ++i) {
                const int eq = body->reference().solveDof(i);
                if (eq<=0 || !model.nodeBC(eq-1)) p.driven = false;
            }
        } else if (!mass.empty()) {
            p.physical = mass.at(model.localIdOf(p.node->getId()));
        }
    }
}

void ContactManager::accept() {
    for (auto& domain : domains_) domain->accept();
}

void ContactDomain::accept() {
    // 零时长为步初。热力迭代可能多次搜索，计数只在接受时推进一次。
    sinceScan_ = trialDt_>0. ? (sinceScan_+1)%kScanFreq : 0;
    if (trialDt_>0.) lastDt_ = trialDt_;
    // 热力迭代可能多次评估同一构形。力被接受后才推进面积向量。
    for (auto& item : points_) {
        auto& p = item.second;
        if (!projected_ && p.node->rigid()) p.areaVec = p.normal;
        // 每个接触域独立保留热量，同一节点上的多个接触对可以采用不同的换步策略。
        if (trialDt_>0.) p.savedQ = p.heat;
        else if (predict_ && lastDt_>0.) {
            adjust_ += p.heat-p.savedQ;
            p.savedQ = p.heat;
        }
    }
    for (Point* pt : probes_) {
        pt->oldFace = pt->newFace;
        pt->spring = pt->trial;
        pt->oldN = pt->newN;
        pt->oldKt = pt->newKt;
        pt->oldV = pt->newV;
        pt->oldDepth = pt->newDepth;
    }
    if (trialDt_>0.) work_ += loss_;
    loss_ = 0.;
}

double ContactManager::assemble(double dt, double visc) {
    // 各域的频率平方上界相加，覆盖同一节点受到多个接触对作用的情况。
    double sum = 0.;
    for (const auto& domain : domains_) sum += domain->assemble(dt,visc);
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
    face.elem = &elem;
    face.label = label;
    face.side = geom.side;
    face.count = geom.count;
    face.radius = geom.reach;
    face.solid = geom.solid;
    face.pad = (geom.solid || geom.reach==0.) ? .5*geom.scale : 0.;
    // 以 E 乘单元提供的长度估计罚刚度。0.1 为 DGFEM 的经验系数。
    face.stiff = .1*sec->material()->young()*geom.scale;
    if (!(geom.scale>0.)) throw std::runtime_error("invalid contact length scale");
    face.slope = face.stiff/(geom.scale*geom.scale);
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
        p.rate2 = std::max(p.rate2,geom.rate2);
        if (geom.rate2>0. && (p.softRate==0. || geom.rate2<p.softRate))
            p.softRate = geom.rate2;
        face.pts[i] = &p;
    }
    (main ? main_ : slave_).push_back(face);
}

void ContactDomain::prepare(const std::string& name, const ContactLaw& law, double weight,
                            bool coupled, bool reverse, bool predict, bool projected, std::size_t pairNo) {
    if (main_.empty() || slave_.empty()) throw std::runtime_error("empty active contact surface");
    name_ = name;
    pairNo_ = pairNo;
    predict_ = predict;
    projected_ = projected;
    law_ = law;
    weight_ = weight;
    // 平衡主从搜索的权重已进入耗散。反向搜索只互换热分配，保持输入面的物理身份。
    eta_ = coupled && law.hasFriction() ? law.eta() : 0.;
    share_ = reverse ? 1.-law.share() : law.share();
    if (law_.hasTemp() || eta_>0.)
        for (const auto& item : points_)
            if (item.first->solveDof(Node::kDofTemperature)<=0)
                throw std::runtime_error("friction heating or temperature dependence requires thermal nodes");
    if (coupled) initialRange();
    // 所有面片加入主面表后再连接节点，避免 vector 扩容使指针失效。
    if (projected_) {
        for (auto& item : points_) item.second.nearFaces.clear();
        for (const Face& face : main_) {
            if (!face.solid) continue;
            for (int i=0; i<face.count; ++i) face.pts[i]->nearFaces.push_back(&face);
        }
    }
    boxes_.resize(2*main_.size());
}

// 实体工具可能已跨过一个平面接触区。按两侧投影确定初始穿入范围，
// 不放大分离侧的搜索距离，不改变间隙、法向、面积或罚刚度。
void ContactDomain::initialRange() {
    const bool master = main_.front().elem->rigid()!=nullptr;
    const auto& plane = master ? slave_ : main_;
    const auto& tool = master ? main_ : slave_;
    const auto& f = plane.front();
    if (!f.solid || f.elem->rigid() || !tool.front().elem->rigid()) return;
    const auto x = f.pts[0]->node->currentCoords();
    const auto a = diff(f.pts[1]->node->currentCoords(),x);
    const auto b = diff(f.pts[f.count-1]->node->currentCoords(),x);
    auto n = cross(a,b);
    unit(n);
    const double tol = std::sqrt(std::numeric_limits<float>::epsilon()*dot(a,a));
    for (const Face& side : plane) {
        if (!side.solid || side.elem->rigid()) return;
        for (int j=0; j<side.count; ++j)
            if (std::abs(dot(n,diff(side.pts[j]->node->currentCoords(),x)))>tol) return;
    }
    double lo = 0., hi = 0.;
    for (const Face& side : tool) {
        if (!side.solid || side.elem->rigid()!=tool.front().elem->rigid()) return;
        for (int j=0; j<side.count; ++j) {
            const double gap = f.side*dot(n,diff(side.pts[j]->node->currentCoords(),x));
            lo = std::min(lo,gap);
            hi = std::max(hi,gap);
        }
    }
    if (lo>=-tol || hi<=tol) return;
    if (!master) initDepth_ = -lo;
    for (Face& side : main_) side.initial = -lo;
}

// 已横跨平面的非圆截面工具旋转后，法向投影可能超出初始包围盒。
// 仅对初始穿入的刚体从面更新搜索余量。最终间隙仍由各面片的当前构形决定。
void ContactDomain::updateRange() {
    if (initDepth_<=0.) return;
    const auto& f = main_.front();
    const auto x = f.pts[0]->node->currentCoords();
    const auto a = diff(f.pts[1]->node->currentCoords(),x);
    const auto b = diff(f.pts[f.count-1]->node->currentCoords(),x);
    auto n = cross(a,b);
    unit(n);
    double depth = initDepth_;
    for (const auto* p : probes_) {
        const auto gap = diff(p->node->currentCoords(),x);
        depth = std::max(depth,-f.side*dot(n,gap));
    }
    for (auto& face : main_) face.initial = depth;
}

// 每次力试算覆盖节点热量。只在最后一次试算后装配，黏着储能和罚阻尼不转热。
void ContactDomain::addHeat(std::vector<HeatSlot>& slots, const std::vector<std::size_t>& index,
                            double dt) const {
    if (!law_.hasFriction()) return;
    double sum = 0.;
    for (const auto& [nd,p] : points_) {
        const int eq = nd->solveDof(Node::kDofTemperature);
        auto& slot = slots.at(index.at(eq));
        slot.onFric = true;
        if (dt<=0. && !predict_) {
            slot.fric += p.savedQ;
            if (lastDt_>0.) slot.fricRate += p.savedQ/lastDt_;
            continue;
        }
        slot.fric += p.heat;
        const double span = dt>0. ? dt : lastDt_;
        if (span>0.) slot.fricRate += p.heat/span;
        sum += p.heat;
    }
    const double target = eta_*loss_;
    if (!std::isfinite(sum) || !std::isfinite(target) ||
        std::abs(sum-target)>1.e-9*std::max(sum,target))
        throw std::runtime_error("friction heat imbalance in contact pair "+name_);
}

void ContactManager::addHeat(std::vector<HeatSlot>& slots, const std::vector<std::size_t>& index,
                             double dt) const {
    for (const auto& domain : domains_) domain->addHeat(slots,index,dt);
}

// 原生接触域提供闭合面覆盖率。显式离散接触对只提供节点约束与热源，
// 不把单点罚力直接解释成已封闭的对流面积。其他域仍可覆盖同一物理表面。
void ContactDomain::registerCoverage() {
    for (const auto* group : {&main_,&slave_})
        for (const Face& f : *group) faces_[{f.elem,f.label}] = &f;
}

double ContactDomain::covered(const Element* elem, const std::string& face, const Node* node) const {
    const auto pos = faces_.find({elem,face});
    if (pos==faces_.end()) return 0.;
    const Face& f = *pos->second;
    for (int i=0; i<f.count; ++i) {
        if (f.pts[i]->node!=node) continue;
        if (f.probe) return f.pts[i]->closed ? 1. : 0.;
        return std::clamp(f.closed[i]/f.area[i],0.,1.);
    }
    return 0.;
}

double ContactManager::covered(const Element* elem, const std::string& face, const Node* node) const {
    // 正反向检测同一区域时取较大覆盖率，避免重扣。
    double ratio = 0.;
    for (const auto& domain : domains_) ratio = std::max(ratio,domain->covered(elem,face,node));
    return ratio;
}

// 在当前构形积分 N_i dA。畸变四边形的四个节点一般不平分面积。
void ContactDomain::update(Face& f) {
    f.area = f.closed = {};
    if (projected_) {
        // 用实际半步速度回溯面积。换步时按新速度及上个有效步长回溯，不改变节点位置。
        const double span = trialDt_>0. ? trialDt_ : lastDt_;
        for (int i=0; i<f.count; ++i) {
            const Node& nd = *f.pts[i]->node;
            f.pos[i] = nd.currentCoords();
            for (int j=0; j<3; ++j) f.pos[i][j] -= span*nd.dofVelHalf(j);
        }
        addArea(f,true);
    }
    for (int i=0; i<f.count; ++i) f.pos[i] = f.pts[i]->node->currentCoords();
    addArea(f,false);
}

void ContactDomain::addArea(Face& f, bool prior) {
    std::array<std::array<double,3>,4> area{}; // 先对每个面内的形函数积分
    const auto a = diff(f.pos[1],f.pos[0]);
    const auto b = diff(f.pos[f.count-1],f.pos[0]);
    const auto c = f.count==4 ? diff(diff(f.pos[2],f.pos[3]),a) : std::array<double,3>{};
    const double g = .5/std::sqrt(3.);
    const int count = f.count==4 ? 4 : 1;
    for (int k=0; k<count; ++k) {
        const double u = .5+((k&1) ? g : -g);
        const double v = .5+((k&2) ? g : -g);
        const double shape[] = {(1.-u)*(1.-v),u*(1.-v),u*v,(1.-u)*v};
        std::array<double,3> du, dv;
        for (int j=0; j<3; ++j) {
            du[j] = a[j]+v*c[j];
            dv[j] = b[j]+u*c[j];
        }
        const auto n = cross(du,dv);
        const double jac = std::sqrt(dot(n,n));
        if (!(jac>0.) || !std::isfinite(jac)) throw std::runtime_error("degenerate contact facet");
        for (int i=0; i<f.count; ++i) {
            Point* p = f.pts[i];
            const double w = f.count==4 ? .25*shape[i] : 1./6.;
            if (prior) {
                p->outArea += w*jac;
                for (int j=0; j<3; ++j) {
                    const double part = w*f.side*n[j];
                    p->areaVec[j] += part;
                    area[i][j] += part;
                }
                continue;
            }
            p->area += w*jac;
            f.area[i] += w*jac;
            for (int j=0; j<3; ++j) p->normal[j] += w*f.side*n[j];
        }
    }
    if (prior) {
        for (int i=0; i<f.count; ++i) f.pts[i]->facets.push_back(area[i]);
    }
}

// 相邻四边形的面内投影同时落在同一条共边上时，改用线段最近点。
// 只接受位于两片法向之间的穿入。自由边、非相邻面和端点不作共边处理。
bool ContactDomain::edgeHit(const Face& f, const Point& pt, double u, double v, Hit& hit) {
    if (!hit.face || hit.face->count!=4 || !hit.face->solid || hit.depth<=0.) return false;
    const int i = v==0. ? 0 : u==1. ? 1 : v==1. ? 2 : u==0. ? 3 : -1;
    if (i<0) return false;
    const int j = (i+1)%4;
    const auto& prev = *hit.face;
    int a = 0, b = 0;
    for (int k=0; k<4; ++k) {
        if (prev.pts[k]==f.pts[i]) a = k;
        else if (prev.pts[k]==f.pts[j]) b = k;
        else if (hit.shape[k]>1.e-12) return false;
    }
    if (prev.pts[a]!=f.pts[i] || prev.pts[b]!=f.pts[j]) return false;
    const auto edge = diff(f.pos[j],f.pos[i]);
    auto gap = diff(pt.node->currentCoords(),f.pos[i]);
    const double t = dot(edge,gap)/dot(edge,edge);
    if (!(t>0. && t<1.)) return false;
    for (int k=0; k<3; ++k) gap[k] -= t*edge[k];
    const double dist = dot(gap,gap);
    if (dist==0. || dot(gap,hit.normal)>=0.) return false;
    // 沿任一面的内切向移动都不应进一步减小距离。
    const auto side = diff(f.pos[(i+3)%4],f.pos[i]);
    const auto next = diff(f.pos[(j+1)%4],f.pos[j]);
    if ((1.-t)*dot(gap,side)+t*dot(gap,next)>0.) return false;
    const int da = (a+1)%4==b ? 3 : 1;
    const auto back = diff(prev.pos[(a+da)%4],prev.pos[a]);
    const auto end = diff(prev.pos[(b+4-da)%4],prev.pos[b]);
    if ((1.-t)*dot(gap,back)+t*dot(gap,end)>0.) return false;
    hit.dist = dist;
    hit.depth = std::sqrt(dist);
    hit.shape = {};
    hit.shape[a] = 1.-t;
    hit.shape[b] = t;
    for (int k=0; k<3; ++k) hit.normal[k] = -gap[k]/hit.depth;
    return true;
}

// 三角形使用重心坐标，双线性四边形在 [0,1]² 内迭代投影。
void ContactDomain::project(const Face& f, const Point& pt, Hit& hit, bool follow) const {
    const auto& x = f.pos;
    const auto r = diff(pt.node->currentCoords(),x[0]);
    const auto a = diff(x[1],x[0]);
    const auto b = diff(x[f.count-1],x[0]);
    double u = .5, v = .5;
    std::array<double,3> du, dv, gap;
    std::array<double,3> axis{};
    const bool planar = projected_ && f.count==4 && f.solid;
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
        // 投影传力时，将四边形和从节点沿中心法向投到同一平面，
        // 再在平面内反求双线性坐标。法向力仍沿命中点的真实局部法线。
        if (planar) {
            axis = cross(diff(x[2],x[0]),diff(x[3],x[1]));
            unit(axis);
        }
        for (int k=0; k<12; ++k) {
            for (int j=0; j<3; ++j) {
                du[j] = a[j]+v*c[j];
                dv[j] = b[j]+u*c[j];
                gap[j] = r[j]-u*du[j]-v*b[j];
            }
            const double an=dot(axis,du), bn=dot(axis,dv), gn=dot(axis,gap);
            const double aa=dot(du,du)-an*an, bb=dot(dv,dv)-bn*bn, ab=dot(du,dv)-an*bn;
            const double det = aa*bb-ab*ab;
            if (!(det>1.e-14*aa*bb)) throw std::runtime_error("singular contact projection");
            const double g=dot(du,gap)-an*gn, h=dot(dv,gap)-bn*gn;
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

    const auto n = cross(du,dv);
    // 横跨初始界面的实体棱边、端面也可能穿入。此时用点到实体边界的
    // 最近投影判定内外，避免从节点平均法向恰好垂直时漏掉整排接触点。
    if (f.initial==0. && f.side*dot(n,pt.normal)>=0.) return;
    const double signedGap = f.side*dot(n,gap)/std::sqrt(dot(n,n));
    const double d = std::sqrt(d2);
    // 实体尚未闭合时也保留邻近投影，给下一增量预留罚刚度。
    // 真实接触优先于分离的面，不能用最近的空隙遮掉已经穿入的面。
    const bool open = signedGap>=range;
    if (planar && !open && range==0. && edgeHit(f,pt,u,v,hit)) return;
    if (hit.face && f.initial>0.) {
        if (d2>=hit.dist) return;
    } else if (hit.face) {
        if (open && hit.depth>0.) return;
        if (open==(hit.depth<=0.) && d2>=hit.dist) return;
    }
    if (range==0. || (signedGap<=0. && f.solid)) {
        // 零厚度实体只有穿入后才产生反力。排除主面边界外的切向投影。
        const double tol2 = f.initial>0. ? std::numeric_limits<float>::epsilon() : 1.e-14;
        const double along = planar ? dot(gap,axis) : signedGap;
        if (d2-along*along>tol2*dot(a,a) || signedGap>f.pad) return;
        // 初始横跨实体面的接触对，搜索余量只限制新候选，不截断持续闭合的局部投影。
        if ((!follow || f.initial==0.) && -signedGap>f.pad+f.initial) return;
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

// 只在当前积分点临时使用，法向阻尼和摩擦共用同一随动运动学。
struct ContactMotion {
    std::array<double,4> du{-1.,1.,0.,0.}, dv{-1.,0.,1.,0.}; // 主面形函数导数
    std::array<double,3> a{}, b{}, gap{}, step{};           // 当前切向基、间隙向量、客观相对增量
    std::array<std::array<double,3>,3> from{}, to{};         // 增量初、末正交基
    std::array<double,3> rate{};                           // 步初相对速度，已扣除主面刚体转动
};

// 有限滑移时以当前命中的主面材料点回溯，跨面后也不沿用旧形函数。
ContactMotion ContactDomain::motion(const Hit& hit, double dt, const std::array<double,3>& x,
                                    const std::array<double,3>& vel) const {
    ContactMotion m;
    const auto& face = *hit.face;
    const auto& w = hit.shape;
    if (face.count==4) {
        const double u = w[1]+w[2], v = w[2]+w[3];
        m.du = {v-1.,1.-v,v,-v};
        m.dv = {u-1.,-u,u,1.-u};
    }
    std::array<double,3> a0{}, b0{}, rel{}, prior{};
    for (int i=0; i<face.count; ++i) {
        const auto& nd = *face.pts[i]->node;
        for (int j=0; j<3; ++j) {
            const double dx = face.pos[i][j]-x[j];
            const double dv = nd.dofVelHalf(j)-vel[j];
            const double old = dx-dt*dv;
            m.a[j] += m.du[i]*dx;
            m.b[j] += m.dv[i]*dx;
            a0[j] += m.du[i]*old;
            b0[j] += m.dv[i]*old;
            m.gap[j] -= w[i]*dx;
            rel[j] -= w[i]*dv;
            prior[j] -= w[i]*old;
        }
    }
    m.from = basis(a0,b0);
    m.to = basis(m.a,m.b);
    // 投影点传力与 v_s - ΣN_i v_i 功共轭，切向历史另按法向变化传递。
    if (projected_) {
        m.rate = rel;
        for (int j=0; j<3; ++j) m.step[j] = dt*rel[j];
        return m;
    }
    if (dt==0.) {
        // 对随动正交基求导。共同转动时，两接触点因间隙产生的速度差为 ω × gap。
        std::array<double,3> da{}, db{};
        for (int i=0; i<face.count; ++i) {
            const auto& nd = *face.pts[i]->node;
            for (int j=0; j<3; ++j) {
                da[j] += m.du[i]*nd.dofVelHalf(j);
                db[j] += m.dv[i]*nd.dofVelHalf(j);
            }
        }
        const auto& e = m.to;
        const double len = dot(m.a,e[0]);
        const double wy = -dot(da,e[2])/len;
        const double wz = dot(da,e[1])/len;
        const double wx = (dot(db,e[2])+wy*dot(m.b,e[0]))/dot(m.b,e[1]);
        std::array<double,3> spin{};
        for (int j=0; j<3; ++j) spin[j] = wx*e[0][j]+wy*e[1][j]+wz*e[2][j];
        m.rate = diff(rel,cross(spin,m.gap));
        return m;
    }
    // g1 - R g0 = dt v_rel + (I - R) g0。共同转动时两项抵消，平移时直接用速度差。
    const auto back = m.from==m.to ? prior : transport(prior,m.from,m.to);
    for (int j=0; j<3; ++j) m.step[j] = dt*rel[j]+(prior[j]-back[j]);
    return m;
}

double ContactDomain::normalRate(const Hit& hit, double dt, const std::array<double,3>& x,
                                 const std::array<double,3>& vel) const {
    const auto m = motion(hit,dt,x,vel);
    // 以增量起点法向分解相对速度，当前法向只负责施力。
    // 否则主面在增量内转动也会把切向滑移的一部分计入压入阻尼。
    if (projected_) return hit.face->side*dot(m.step,m.from[2])/dt;
    return dot(m.step,hit.normal)/dt;
}

void ContactDomain::friction(Point& p, const Hit& hit, double dt, double kt, double ct,
                             const std::array<double,3>& x, const std::array<double,3>& vel,
                             double tempS) {
    const auto m = motion(hit,dt,x,vel);
    const auto& face = *hit.face;
    const auto& n = hit.normal;
    // 换步预测以新的相对速度和上个实际增量构造切向试量。几何、法向间隙和时钟均不推进。
    const bool restart = dt==0. && predict_ && lastDt_>0. && p.oldKt>0.;
    const double span = restart ? lastDt_ : dt;
    auto ds = m.step;
    if (restart) {
        const double vn = dot(m.rate,n);
        for (int j=0; j<3; ++j) ds[j] = span*(m.rate[j]-vn*n[j]);
    }
    // 投影点的各向同性摩擦只随切平面法向变化，不引入主面绕法向的面内自旋。
    // 含力偶补偿的格式仍在随主面转动的材料基底中保存历史。
    const auto oldN = projected_ ? p.oldN : transport(p.oldN,m.from,m.to);
    auto slip = projected_ ? p.spring : transport(p.spring,m.from,m.to);
    // 跨面片时用最小转动将旧弹簧带到新切平面。脱离后该点历史清零。
    const double align = 1.+dot(oldN,n);
    if (align>1.e-12) {
        const double rot = dot(slip,n)/align;
        for (int j=0; j<3; ++j) slip[j] -= rot*(oldN[j]+n[j]);
    } else slip = {};

    // 投影点跨越不同节点质量或面积时，按旧切向力恢复等效弹簧位移。
    // 避免罚刚度变化在零滑移时产生额外力和阻尼。
    const double priorK = projected_ ? kt : p.oldKt;
    if (projected_ && p.oldKt>0.) {
        const double factor = p.oldKt/kt;
        for (double& x0 : slip) x0 *= factor;
    }
    const double dn = dot(ds,n);
    // 显式投影格式用整个增量的切向试量。首次闭合只截断法向阻尼的穿入行程。
    const double part = !projected_ && -dn>hit.depth ? hit.depth/(-dn) : 1.;
    const auto old = slip;
    for (int j=0; j<3; ++j) slip[j] += part*(ds[j]-dn*n[j]);

    // Coulomb 径向返回。只把不可恢复滑移计入耗散，黏着弹簧储能单独保留。
    double temp = 0.;
    for (int i=0; i<face.count; ++i) temp += hit.shape[i]*face.pts[i]->node->temp();
    const double mu = law_.mu(.5*(tempS+temp));
    if (mu==0.) return;
    // 负的卸载阻尼不能形成摩擦承载力。旧弹簧释放时仍有切向阻尼。
    const double cap = mu*std::max(0.,p.load)/weight_;
    const double norm = std::sqrt(dot(slip,slip));
    const double limit = cap/kt;
    const double scale = norm>limit ? limit/norm : 1.;
    p.newN = n;
    p.newKt = kt;
    // CARRY 只重算阻尼，PREDICT 使用上面的试量做同一个径向返回。
    std::array<double,3> rate{};
    if (span==0. && lastDt_>0. && p.oldKt>0. && ct>0.) {
        const double vn = dot(m.rate,n);
        // 用上一实际增量估计可恢复部分。先返回库仑圆，再算阻尼；
        // 高倍率缩放和转向时，不能直接把全滑动速度乘以切向阻尼。
        std::array<double,3> pred{};
        for (int j=0; j<3; ++j) pred[j] = old[j]+lastDt_*(m.rate[j]-vn*n[j]);
        const double mag = std::sqrt(dot(pred,pred));
        const double ratio = mag>limit ? limit/mag : 1.;
        for (int j=0; j<3; ++j) rate[j] = (ratio*pred[j]-old[j])/lastDt_;
    }
    for (int j=0; j<3; ++j) {
        p.trial[j] = scale*slip[j];
        // 切向黏性项只作用于可恢复滑移率，不能对持续滑动重复施加阻尼。
        if (span>0.) rate[j] = (p.trial[j]-old[j])/span;
        p.shear[j] = -weight_*(kt*p.trial[j]+ct*rate[j]);
    }
    if (span>0. && norm>limit) {
        // 投影格式中，对不可恢复滑移做功的是两端切向弹簧力的矢量平均。
        // 径向返回方向为 slip/norm，故旧力须先投影。完全反向卸载不产生负热量。
        const double start = projected_ ? priorK*dot(old,slip)/norm
                                        : priorK*std::sqrt(dot(old,old));
        const double mean = .5*std::max(0.,start+cap);
        const double loss = weight_*mean*(norm-limit);
        loss_ += loss;
        p.heat += share_*eta_*loss;
        for (int i=0; i<face.count; ++i)
            face.pts[i]->heat += hit.shape[i]*(1.-share_)*eta_*loss;
    }

    // 投影点传力只按形函数分配等大反力。存在穿透时切向力可形成残余力偶。
    if (projected_) return;
    // 罚穿透使两作用点不重合。用主面形函数梯度补偿切向力的力偶，合力不变。
    const auto& a = m.a;
    const auto& b = m.b;
    const auto& gap = m.gap;
    const double aa = dot(a,a), ab = dot(a,b), bb = dot(b,b);
    const double det = aa*bb-ab*ab;
    const double sa = dot(a,p.shear), sb = dot(b,p.shear);
    const double s = (sa*bb-sb*ab)/det, t = (sb*aa-sa*ab)/det;
    // 两面倾斜或壳节点投到主面边界时，间隙与主面法向可能不平行。
    // 补偿切力在主面法向上的分量与间隙切向分量形成的剩余力偶。
    const double ga = dot(a,gap), gb = dot(b,gap);
    const double gu = (ga*bb-gb*ab)/det, gv = (gb*aa-ga*ab)/det;
    for (int i=0; i<face.count; ++i) {
        const double arm = m.du[i]*s+m.dv[i]*t;
        const double off = m.du[i]*gu+m.dv[i]*gv;
        for (int j=0; j<3; ++j)
            face.pts[i]->force[j] += arm*gap[j]-off*(p.shear[j]-s*a[j]-t*b[j]);
    }
}

void ContactDomain::apply(Point& pt, const Hit& hit, double dt, double visc) {
    if (hit.depth<=0. && law_.slope()==0.) return;
    const auto& face = *hit.face;
    const bool project = pt.node->rigid() && !face.pts[0]->node->rigid();
    // 投影点格式用增量初面积将压力斜率换成力斜率，穿入量取当前构形。
    double area = project ? 0. : (projected_ ? pt.outArea : pt.area);
    double mass = project ? 0. : nodeMass(*pt.node,0);
    double base = project ? 0. : (pt.physical>0. ? pt.physical : mass);
    double minMass = pt.driven ? std::numeric_limits<double>::max() : nodeMass(*pt.node,0);
    double rate2 = project ? 0. : (projected_ ? pt.softRate : pt.rate2);
    // 刚性从面没有独立惯量。用主面投影点的可变形节点影响面积、质量定义罚弹簧。
    for (int i=0; i<face.count; ++i) {
        const Point& q = *face.pts[i];
        const double w = hit.shape[i];
        const double m = nodeMass(*q.node,0);
        if (!q.driven) minMass = std::min(minMass,m);
        if (project) {
            area += w*(projected_ ? q.outArea : q.area);
            rate2 += w*(projected_ ? q.softRate : q.rate2);
            mass += w*m;
            base += w*(q.physical>0. ? q.physical : m);
        }
    }
    const double hard = std::min(pt.stiff,face.stiff);
    const double kn = law_.slope()>0. ? law_.slope()*area : hard;
    // 无用户切向斜率时，以可变形体局部波速估计硬接触弹簧。
    // 0.6 为规则砖小滑移对照所得的无量纲系数，不修改模型推进的稳定步长公式。
    double kt = 0.;
    if (law_.hasFriction()) {
        const double factor = std::hypot(1.,visc)+visc;
        kt = rate2>0. ? .6*base*rate2*factor*factor : hard;
        if (law_.tangent()>0.) kt = law_.tangent()*area;
    }
    const double cn = 2.*law_.damp()*std::sqrt(mass*kn);
    const double ct = kt>0. ? 2.*law_.damp()*law_.fraction()*std::sqrt(mass*kt) : 0.;
    if (hit.depth>0.) {
        pt.newDepth = hit.depth;
        pt.load = weight_*kn*hit.depth;
        // 接续步的零时刻沿用已接受的法向相对速度。
        const Node& nd = *pt.node;
        const std::array<double,3> vel{nd.dofVelHalf(0),nd.dofVelHalf(1),nd.dofVelHalf(2)};
        pt.newV = pt.oldV;
        if (dt>0. && cn>0.) {
            // 点面首次穿入只累计闭合区位移。Mortar 先在面上积分，不能在开隙点截断。
            // 连续闭合差分两端的穿入量。跨越不相邻面片重新命中时，
            // 旧穿入量属于另一材料点，不能把这段几何跳跃计为阻尼速度。
            const bool same = !pt.oldFace || adjacent(*pt.oldFace,face);
            const double rate = projected_ && same && pt.oldDepth>0. ? (pt.oldDepth-hit.depth)/dt
                : normalRate(hit,dt,nd.currentCoords(),vel);
            pt.newV = std::max(rate,-hit.depth/dt);
        }
        pt.load = law_.normalLoad(pt.load-weight_*cn*pt.newV);
        pt.closed = pt.load>0. || law_.slope()>0.;
        // 库仑上限用包含法向阻尼的实际压紧力。
        if (kt>0. && (pt.load>0. || pt.oldKt>0.)) {
            friction(pt,hit,dt,kt,ct,nd.currentCoords(),vel,nd.temp());
        }
        for (int j=0; j<3; ++j) pt.force[j] = pt.load*hit.normal[j];
    }

    // 阻尼中心差分稳定因子，按两侧最小节点质量估计，包含闭合前邻近的 LINEAR 面。
    const double k = weight_*(kn+kt);
    const double ratio = weight_*(cn+ct)/std::sqrt(2.*minMass*k);
    const double factor = std::hypot(1.,ratio)+ratio;
    const double row = 2.*k*factor*factor;
    if (!std::isfinite(row)) throw std::runtime_error("invalid contact penalty stiffness");
    pt.row += row;
    for (int i=0; i<face.count; ++i) {
        Point& q = *face.pts[i];
        const double w = hit.shape[i];
        q.row += row*w;
        q.load += w*pt.load;
        if (pt.closed) face.closed[i] += w*pt.area;
        for (int j=0; j<3; ++j) {
            q.force[j] -= w*pt.force[j];
            q.shear[j] -= w*pt.shear[j];
        }
    }
}

double ContactDomain::assemble(double dt, double visc) {
    trialDt_ = dt;
    loss_ = 0.;
    for (auto& item : points_) {
        Point& p = item.second;
        p.normal = p.force = p.shear = p.trial = p.newN = {};
        if (projected_) {
            p.areaVec = {};
            p.facets.clear(); // 复用上一增量的容量
            p.outArea = 0.;
        }
        p.area = p.load = p.row = p.newKt = p.newV = p.newDepth = p.heat = 0.;
        p.closed = false;
    }
    for (Face& f : slave_) update(f);
    updateRange();
    // 叶节点按主面单元顺序存放。只刷新当前包围盒，复用树和节点索引。
    const auto count = main_.size();
    for (std::size_t i=0; i<count; ++i) {
        Face& f = main_[i];
        update(f);
        Box& box = boxes_[count+i];
        std::array<double,3> normal{};
        if (f.initial>0.) {
            normal = cross(diff(f.pos[1],f.pos[0]),diff(f.pos[f.count-1],f.pos[0]));
            unit(normal);
        }
        for (int j=0; j<3; ++j) {
            double lo=f.pos[0][j], hi=lo;
            for (int a=1; a<f.count; ++a) {
                lo = std::min(lo,f.pos[a][j]);
                hi = std::max(hi,f.pos[a][j]);
            }
            const double dx = -f.initial*f.side*normal[j];
            box.lo[j] = lo-f.radius-f.pad+std::min(0.,dx);
            box.hi[j] = hi+f.radius+f.pad+std::max(0.,dx);
        }
    }
    for (std::size_t i=count-1; i>0; --i) {
        for (int j=0; j<3; ++j) {
            boxes_[i].lo[j] = std::min(boxes_[2*i].lo[j],boxes_[2*i+1].lo[j]);
            boxes_[i].hi[j] = std::max(boxes_[2*i].hi[j],boxes_[2*i+1].hi[j]);
        }
    }
    integrate(dt,visc);
    double freq2 = 0.;
    for (auto& item : points_) {
        Point& p = item.second;
        if (!projected_) p.outArea = p.area;
        if (p.row==0.) continue;
        if (!projected_ && p.node->rigid() && p.load!=0.) {
            // 刚体棱边相邻面不共面。沿法向合力投影步初面积向量，避免用整片
            // 侧面稀释端部压力。掠接触用 10% 面积下限，系对照试验辨识的近似。
            const auto& area = dt>0. ? p.areaVec : p.normal;
            const double norm = std::sqrt(dot(p.force,p.force));
            if (norm>0. && dot(area,area)>0.) {
                const double proj = std::abs(dot(area,p.force))/norm;
                p.outArea = std::clamp(proj,.1*p.area,p.area);
            }
        }
        for (int j=0; j<3; ++j) {
            const double mass = nodeMass(*p.node,j);
            if (!p.driven) freq2 = std::max(freq2,p.row/mass);
            // 两侧接触力属于系统内力。求解器采用 Fext - Fint，避免计入外载功。
            p.node->addIntForce(j,-p.force[j]-p.shear[j]);
        }
    }
    return freq2;
}

bool ContactDomain::interior(const Hit& hit) {
    if (!hit.face || hit.depth<=0.) return false;
    // 面外投影会被钳制到边界。共边处交给全局搜索处理两侧法向。
    for (int j=0; j<hit.face->count; ++j)
        if (hit.shape[j]<=1.e-12) return false;
    return true;
}

bool ContactDomain::adjacent(const Face& a, const Face& b) {
    if (&a==&b) return true;
    for (int i=0; i<a.count; ++i)
        for (int j=0; j<b.count; ++j)
            if (a.pts[i]==b.pts[j]) return true;
    return false;
}

// 已离开原面时允许绕过直角棱边。仍在面内时，不能仅因旁边的
// 正交面距离更短就换面，否则会把两条法向上的距离差当作速度。
static const double normalTol = std::sqrt(std::numeric_limits<float>::epsilon());

// 对连续闭合的实体面，先沿原面跟踪，再查找共节点的一圈面片。
bool ContactDomain::track(const Point& pt, Hit& hit) const {
    if (!pt.oldFace) return false;
    const Face& last = *pt.oldFace;
    Hit trial;
    trial.dist = std::numeric_limits<double>::infinity();
    project(last,pt,trial,true);
    if (trial.face) {
        if (!interior(trial)) return false;
        hit = trial;
        return true;
    }
    const auto& x = last.pos;
    auto prior = cross(diff(x[1],x[0]),diff(x[last.count-1],x[0]));
    unit(prior);
    for (int i=0; i<last.count; ++i) {
        for (const auto* face : last.pts[i]->nearFaces) {
            if (face==&last) continue;
            Hit next;
            next.dist = std::numeric_limits<double>::infinity();
            project(*face,pt,next,true);
            if (!interior(next) || next.dist>=trial.dist) continue;
            if (last.side*dot(next.normal,prior) >= -normalTol) trial = next;
        }
    }
    if (!trial.face) return false;
    hit = trial;
    return true;
}

void ContactDomain::integrate(double dt, double visc) {
    // Abaqus/Explicit 双表面接触对在步初和每 100 个增量重新全局定位。
    const bool local = projected_ && dt>0.;
    const bool scan = sinceScan_+1==kScanFreq;
    for (Face& f : slave_) f.probe = true;
    for (Point* p : probes_) {
        Hit hit;
        hit.dist = std::numeric_limits<double>::infinity();
        if (!local || !track(*p,hit)) {
            search(1,*p,hit);
        } else if (scan) {
            // 全局重搜可以纠正滑过棱边的跟踪，但在深穿入时不能只凭
            // 欧氏距离从持续闭合的面直接跳到实体另一侧。
            Hit best;
            best.dist = std::numeric_limits<double>::infinity();
            search(1,*p,best);
            if (best.face && best.depth>0. && best.dist<hit.dist &&
                adjacent(*hit.face,*best.face) && dot(hit.normal,best.normal)>normalTol)
                hit = best;
        }
        p->newFace = nullptr;
        if (projected_ && hit.face && hit.face->solid && hit.depth>0.)
            p->newFace = hit.face;
        if (hit.face) apply(*p,hit,dt,visc);
    }
}

std::array<double,3> ContactDomain::force(const Node* node) const {
    const auto it = points_.find(node);
    if (it==points_.end()) return {};
    return it->second.force;
}

std::array<double,3> ContactDomain::shear(const Node* node, bool stress) const {
    const auto it = points_.find(node);
    if (it==points_.end()) return {};
    auto value = it->second.shear;
    if (!stress) return value;
    const double area = projected_ ? shearArea(node,value) : it->second.area;
    if (area<=0.) return {};
    for (double& x : value) x /= area;
    return value;
}

double ContactDomain::pressure(const Node* node) const {
    const auto it = points_.find(node);
    if (it==points_.end() || it->second.outArea<=0.) return 0.;
    return it->second.load/it->second.outArea;
}

// 面积向量平行于法向力的分量用于压力，垂直于切向力的分量用于剪应力。
// 两个方向分别投影，避免掠过棱边时把很小的法向投影面积用作剪切面积。
double ContactDomain::shearArea(const Node* node, const std::array<double,3>& shear) const {
    const auto it = points_.find(node);
    if (it==points_.end()) return 0.;
    const auto& p = it->second;
    const double sq = dot(shear,shear);
    if (sq==0.) return p.outArea;
    // 剪切面积为各面在垂直于切向力方向的投影长度之和。
    // 棱边两侧方向不同，先相加再投影会缩小面积，放大输出剪应力。
    double area = 0.;
    for (const auto& part : p.facets) {
        const auto vec = cross(part,shear);
        area += std::sqrt(dot(vec,vec));
    }
    return std::clamp(area/std::sqrt(sq),.1*p.outArea,p.outArea);
}

// 同一接触对的两次搜索先合并力，再对节点面积向量投影。沿外法向压入取正。
// 近掠接触的 10% 面积下限沿用现有离散近似，不改动力学反力或摩擦承载力。
double ContactDomain::projectedArea(const Node* node, const std::array<double,3>& force) const {
    const auto it = points_.find(node);
    if (it==points_.end()) return 0.;
    const auto& p = it->second;
    const double mag = std::sqrt(dot(force,force));
    if (mag==0.) return p.outArea;
    return std::clamp(std::abs(dot(p.areaVec,force))/mag,.1*p.outArea,p.outArea);
}

double ContactDomain::pressure(const Node* node, const std::array<double,3>& force) const {
    const double area = projectedArea(node,force);
    if (area<=0.) return 0.;
    const double mag = std::sqrt(dot(force,force));
    return (dot(points_.at(node).areaVec,force)>0. ? -mag : mag)/area;
}
} // namespace DGFEM
