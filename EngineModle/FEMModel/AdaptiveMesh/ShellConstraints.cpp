#include "AdaptiveMesh.h"
#include "../Element/Structural/Shell/S4R.h"
#include "../FemModle.h"
#include "Core/Element.h"
#include "Core/Part.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <set>

namespace DGFEM {

// 先由 buildEdges 匹配完整边。未配对边只允许映射到恰好两条完整子边。
void AdaptiveMesh::interfaces(FemModle& m, Part& part) {
    std::map<std::pair<int,int>,std::pair<Element*,int>> open;
    for (Node* n : part.nodes()) n->hanging_=false;
    std::vector<HangNode> rows;
    for (const auto& h : hangNodes_)
        if (m.findNode(h.nodeId)->part()!=&part) rows.push_back(h);
    for (Element* el : part.elements()) {
        if (!el->meshActive() || el->category()!=Element::Category::Shell) continue;
        const int count=el->numNodes();
        for (int e=0;e<count;++e) {
            if (el->edgeAdj_[2*e].elementId) continue;
            const int a=el->nodeId(e), b=el->nodeId((e+1)%count);
            open.emplace(std::minmax(a,b),std::make_pair(el,e));
        }
    }
    for (const auto& [key,use] : open) {
        auto it=midIds_.find(key);
        if (it==midIds_.end()) continue;
        Node* mid=m.findNode(it->second);
        if (!mid || !mid->meshActive()) continue;
        Element* coarse=use.first;
        const int e=use.second;
        if (coarse->type()!="S4R" || mid->hanging_) throw std::runtime_error("invalid coarse interface");
        const int a=coarse->nodeId(e), b=coarse->nodeId((e+1)%4);
        const int ids[]={a,mid->getId(),b};
        for (int i=0;i<2;++i) {
            auto side=open.find(std::minmax(ids[i],ids[i+1]));
            if (side==open.end()) throw std::runtime_error("incomplete 2:1 edge cover");
            auto* fine=side->second.first;
            const int j=side->second.second;
            if (fine->type()!="S4R" || fine->level()!=coarse->level()+1 ||
                fine->edgeAdj_[2*j].elementId || fine->nodeId(j)!=ids[i+1])
                throw std::runtime_error("invalid 2:1 edge orientation or level");
            coarse->edgeAdj_[2*e+i]={fine->globalElementId(),j,i,true};
            fine->edgeAdj_[2*j]={coarse->globalElementId(),e,i,true};
        }
        mid->hanging_=true;
        rows.push_back({mid->getId(),{a,b}});
    }

    // 拓扑排序使级联约束先更新主节点。约束环不可进入时间积分。
    hangNodes_.clear();
    std::set<int> done;
    while (done.size()<rows.size()) {
        const auto old=done.size();
        for (const auto& row : rows) {
            if (done.count(row.nodeId)) continue;
            bool ready=true;
            for (int id : row.masters)
                if (m.findNode(id)->hanging() && !done.count(id)) ready=false;
            if (!ready) continue;
            hangNodes_.push_back(row);
            done.insert(row.nodeId);
        }
        if (done.size()==old) throw std::runtime_error("cyclic or duplicate shell constraints");
    }
}

namespace {
std::array<double,3> cross3(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

std::array<double,4> quat(const Node& n) {
    const double t=std::hypot(n.rot(0),n.rot(1),n.rot(2));
    const double w=t<1.e-12 ? .5 : std::sin(.5*t)/t;
    return {std::cos(.5*t),w*n.rot(0),w*n.rot(1),w*n.rot(2)};
}

// 最短弧中点 Rm = sqrt(Rb Ra^T) Ra。r 为半相对转动的 Rodrigues 参数。
std::array<double,3> midpoint(const Node& a, const Node& b, Node* dst) {
    const auto p=quat(a);
    auto q=quat(b);
    const double dot=std::inner_product(p.begin(),p.end(),q.begin(),0.);
    if (std::abs(dot)<1.e-8) throw std::runtime_error("ambiguous shell edge rotation");
    if (dot<0.) for (auto& x : q) x=-x;
    if (dst) {
        const double s=p[0]+q[0];
        const double v=std::hypot(p[1]+q[1],p[2]+q[2],p[3]+q[3]);
        const double scale=(s<0.?-1.:1.)*(v<1.e-12 ? 1. : 2.*std::atan2(v,std::abs(s))/v);
        for (int i=0;i<3;++i) dst->setRot(i,(p[i+1]+q[i+1])*scale);
    }
    const auto c=cross3({p[1],p[2],p[3]},{q[1],q[2],q[3]});
    std::array<double,3> r;
    for (int i=0;i<3;++i) r[i]=(p[0]*q[i+1]-q[0]*p[i+1]+c[i])/(1.+std::abs(dot));
    return r;
}

// 对空间角速度求导得到偏置项 -rdot × (wb-wa)/2。
std::array<double,3> bias(const Node& a, const Node& b, const std::array<double,3>& r, bool half) {
    std::array<double,3> sum{},diff{};
    for (int i=0;i<3;++i) {
        const double wa=half ? a.angVelHalf(i) : a.angVel(i);
        const double wb=half ? b.angVelHalf(i) : b.angVel(i);
        sum[i]=wb+wa;
        diff[i]=wb-wa;
    }
    const double rr=std::inner_product(r.begin(),r.end(),r.begin(),0.);
    const double dr=std::inner_product(r.begin(),r.end(),diff.begin(),0.);
    auto rate=cross3(sum,r);
    for (int i=0;i<3;++i) rate[i]=-.25*(.5*(1.-rr)*diff[i]+rate[i]+dr*r[i]);
    return cross3(rate,diff);
}

struct Term {
    Node* n; // 活动物理节点，可能是另一行的从节点
    int c; // 机械分量
    double w; // 约束矩阵 C 的系数
    double inv; // 给定加速度的分量逆质量置零
    int slot; // 本次局部矩阵向量乘的临时下标
};

struct Row {
    std::vector<Term> terms;
    double rhs=0.; // 约束残差 C a_free - b
};

void product(const std::vector<Row>& rows, const std::vector<double>& p,
             std::vector<double>& v, std::vector<double>& work) {
    std::fill(work.begin(),work.end(),0.);
    for (std::size_t i=0;i<rows.size();++i)
        for (const auto& t : rows[i].terms) work[t.slot]+=t.inv*t.w*p[i];
    std::fill(v.begin(),v.end(),0.);
    for (std::size_t i=0;i<rows.size();++i)
        for (const auto& t : rows[i].terms) v[i]+=t.w*work[t.slot];
}

// 局部求解 C M^-1 C^T，不把 T^T M T 的交叉惯性丢掉。
void project(std::vector<Row>& rows, std::size_t size) {
    const auto count=rows.size();
    std::vector<double> x(count),r(count),p(count),v(count),work(size);
    for (std::size_t i=0;i<count;++i) {
        double diag=0.;
        for (const auto& t : rows[i].terms) diag+=t.w*t.w*t.inv;
        if (!(diag>0.) || !std::isfinite(diag)) throw std::runtime_error("invalid constraint mass");
        const double s=1./std::sqrt(diag);
        for (auto& t : rows[i].terms) t.w*=s;
        r[i]=p[i]=s*rows[i].rhs;
    }
    double rr=std::inner_product(r.begin(),r.end(),r.begin(),0.);
    const double tol=rr*1.e-22;
    for (std::size_t it=0;rr>tol && it<2*count+4;++it) {
        product(rows,p,v,work);
        const double den=std::inner_product(p.begin(),p.end(),v.begin(),0.);
        if (!(den>0.)) throw std::runtime_error("singular shell constraints");
        const double alpha=rr/den;
        for (std::size_t i=0;i<count;++i) {
            x[i]+=alpha*p[i];
            r[i]-=alpha*v[i];
        }
        const double next=std::inner_product(r.begin(),r.end(),r.begin(),0.);
        for (std::size_t i=0;i<count;++i) p[i]=r[i]+next/rr*p[i];
        rr=next;
    }
    if (!std::isfinite(rr) || rr>tol) throw std::runtime_error("constraint residual did not converge");
    for (std::size_t i=0;i<count;++i)
        for (const auto& t : rows[i].terms) t.n->accelRef(t.c)-=t.inv*t.w*x[i];
}
} // namespace

namespace {
// 对球面中点关系求一阶和二阶导数。独立新节点和悬挂中点遵守同一转动约束。
void mapMid(Node& dst, const Node& a, const Node& b) {
    std::array<double,3> r, dv, da, spin, corr, extra;
    r = midpoint(a,b,&dst);
    for (int i=0; i<3; ++i) {
        dv[i] = b.angVel(i)-a.angVel(i);
        da[i] = b.angAccel(i)-a.angAccel(i);
    }
    spin = cross3(r,dv);
    corr = cross3(r,da);
    extra = bias(a,b,r,false);
    for (int i=0; i<3; ++i) {
        dst.setAngVel(i,.5*(a.angVel(i)+b.angVel(i)-spin[i]));
        dst.setAngAccel(i,.5*(a.angAccel(i)+b.angAccel(i)-corr[i])+extra[i]);
    }
}
} // namespace

void S4R::mapNode(Node& dst, const std::vector<Node*>& src) const {
    // 边中点和中心点的双线性形函数权重分别是 1/2 和 1/4。
    if (src.size()!=2 && src.size()!=4) throw std::invalid_argument("invalid S4R interpolation stencil");
    const double w = 1. / src.size();
    for (int i=0; i<3; ++i) {
        double u=0., v=0., a=0.;
        for (const auto* n : src) {
            if (!n || n==&dst) throw std::invalid_argument("invalid S4R source node");
            u += w*n->disp(i);
            v += w*n->vel(i);
            a += w*n->accel(i);
        }
        dst.setDisp(i,u);
        dst.setVel(i,v);
        dst.setAccel(i,a);
    }
    if (src.size()==2) {
        mapMid(dst,*src[0],*src[1]);
    } else {
        Node a,b;
        mapMid(a,*src[0],*src[1]);
        mapMid(b,*src[3],*src[2]);
        mapMid(dst,a,b);
    }
    // 新生节点没有上一半步历史，下一增量从整点状态重新起步。
    for (int i=0; i<Node::kNDof; ++i) dst.setVelHalf(i,dst.vel(i));
}

void AdaptiveMesh::motion(FemModle& m, bool half) const {
    for (const auto& h : hangNodes_) {
        Node& a=*m.findNode(h.masters[0]);
        Node& b=*m.findNode(h.masters[1]);
        Node& n=*m.findNode(h.nodeId);
        const auto r=midpoint(a,b,&n);
        std::array<double,3> diff{};
        for (int i=0;i<3;++i) {
            n.setDisp(i,.5*(a.disp(i)+b.disp(i)));
            diff[i]=half ? b.angVelHalf(i)-a.angVelHalf(i) : b.angVel(i)-a.angVel(i);
        }
        const auto spin=cross3(r,diff);
        for (int i=0;i<6;++i) {
            const double corr=i<3 ? 0. : spin[i-3];
            if (half) n.setVelHalf(i,.5*(a.velHalf(i)+b.velHalf(i)-corr));
            else n.setVel(i,.5*(a.vel(i)+b.vel(i)-corr));
        }
    }
}

void AdaptiveMesh::enforce(FemModle& m, bool half) const {
    std::vector<Row> rows;
    std::map<std::pair<int,int>,int> slots;
    for (const auto& h : hangNodes_) {
        Node* a=m.findNode(h.masters[0]);
        Node* b=m.findNode(h.masters[1]);
        Node* n=m.findNode(h.nodeId);
        const auto r=midpoint(*a,*b,nullptr);
        const auto base=bias(*a,*b,r,half);
        for (int i=0;i<6;++i) {
            n->setAccel(i,n->forceAccel(i));
            auto& row=rows.emplace_back();
            row.terms={{n,i,1.},{a,i,-.5},{b,i,-.5}};
            if (i>=3) {
                const int j=(i-3+1)%3, k=(i-3+2)%3;
                row.terms.push_back({a,3+k,-.5*r[j]});
                row.terms.push_back({b,3+k, .5*r[j]});
                row.terms.push_back({a,3+j, .5*r[k]});
                row.terms.push_back({b,3+j,-.5*r[k]});
                row.rhs=-base[i-3];
            }
        }
    }
    for (auto& row : rows) {
        for (auto& t : row.terms) {
            const int eq=t.n->solveDof(t.c);
            const bool fixed=eq>0 && m.nodeBC(eq-1);
            t.inv=fixed ? 0. : 1./t.n->dofMass(t.c);
            t.slot=slots.emplace(std::make_pair(t.n->getId(),t.c),static_cast<int>(slots.size())).first->second;
            row.rhs+=t.w*t.n->accel(t.c);
        }
    }
    project(rows,slots.size());
}
} // namespace DGFEM
