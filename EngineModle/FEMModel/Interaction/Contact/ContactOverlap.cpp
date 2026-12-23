#include "SurfaceContact.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DGFEM {
namespace {

ContactUV sub(ContactUV a, ContactUV b) { return {a.u-b.u,a.v-b.v}; }
double det(ContactUV a, ContactUV b) { return a.u*b.v-a.v*b.u; }

std::array<double,3> diff(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}

double dot(const std::array<double,3>& a, const std::array<double,3>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

std::array<double,3> cross(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

void unit(std::array<double,3>& v) {
    const double len = std::sqrt(dot(v,v));
    if (!(len>0.)) throw std::runtime_error("invalid contact projection basis");
    for (double& x : v) x /= len;
}

// 投影基底由从面中心两条协变切向量确定，正向与节点绕序一致。
struct Plane {
    std::array<double,3> u{}, v{}, n{}, origin{};
    Plane(const std::array<std::array<double,3>,4>& x, int count) {
        origin = x[0];
        u = diff(x[1],origin);
        const auto a = diff(x[2],origin);
        const auto b = count==4 ? diff(x[3],x[1]) : diff(origin,x[1]);
        n = cross(a,b);
        unit(n);
        v = cross(n,u);
        unit(v);
        u = cross(v,n);
    }
};

// 同时保留投影和高度，四边形的高度和形函数使用双线性逆映射。
struct FlatFace {
    std::array<ContactUV,4> xy{};
    std::array<double,4> z{};
    int count;
    FlatFace(const Plane& p, const std::array<std::array<double,3>,4>& x, int size)
        : count(size) {
        for (int i=0; i<count; ++i) {
            const auto r = diff(x[i],p.origin);
            xy[i] = {dot(r,p.u),dot(r,p.v)};
            z[i] = dot(r,p.n);
        }
    }
    double turn(int i) const {
        return det(sub(xy[(i+1)%count],xy[i]),sub(xy[(i+2)%count],xy[i]));
    }
    ContactUV inverse(ContactUV q) const {
        const auto a = sub(xy[1],xy[0]), b = sub(xy[count-1],xy[0]);
        const auto c = count==4 ? sub(sub(xy[2],xy[3]),a) : ContactUV{};
        const auto r = sub(q,xy[0]);
        double u=.5, v=.5;
        for (int i=0; i<20; ++i) {
            const ContactUV du{a.u+v*c.u,a.v+v*c.v}, dv{b.u+u*c.u,b.v+u*c.v};
            const ContactUV rem{r.u-u*du.u-v*b.u,r.v-u*du.v-v*b.v};
            const double jac = det(du,dv);
            if (jac==0.) throw std::runtime_error("singular projected contact face");
            const double s = det(rem,dv)/jac, t = det(du,rem)/jac;
            u+=s;
            v+=t;
            if (std::abs(s)+std::abs(t)<1.e-11) {
                if (std::min(u,v)<-1.e-8 || std::max(u,v)>1.+1.e-8 || (count==3 && u+v>1.+1.e-8))
                    break;
                return {std::clamp(u,0.,1.),std::clamp(v,0.,1.)};
            }
        }
        throw std::runtime_error("projected contact inverse mapping failed");
    }
    std::array<double,4> shape(ContactUV q) const {
        const auto uv = inverse(q);
        const double u=uv.u, v=uv.v;
        if (count==3) return {1.-u-v,u,v,0.};
        return {(1.-u)*(1.-v),u*(1.-v),u*v,(1.-u)*v};
    }
    double height(const std::array<double,4>& w) const {
        double h = 0.;
        for (int i=0; i<count; ++i) h+=w[i]*z[i];
        return h;
    }
    double stretch(const std::array<double,4>& w) const {
        // dA / dA_proj，翘曲四边形的面内积分保留真实曲面面积。
        const double u = count==4 ? w[1]+w[2] : 0.;
        const double v = count==4 ? w[2]+w[3] : 0.;
        const auto a = sub(xy[1],xy[0]), b = sub(xy[count-1],xy[0]);
        const auto c = count==4 ? sub(sub(xy[2],xy[3]),a) : ContactUV{};
        const double h = count==4 ? z[2]-z[3]-z[1]+z[0] : 0.;
        const std::array<double,3> du{a.u+v*c.u,a.v+v*c.v,z[1]-z[0]+v*h};
        const std::array<double,3> dv{b.u+u*c.u,b.v+u*c.v,z[count-1]-z[0]+u*h};
        const auto n = cross(du,dv);
        return std::sqrt(dot(n,n))/std::abs(n[2]);
    }
};

// 依次用从面的各条边裁剪主面。相邻面共享边只占零面积。
void clip(std::vector<ContactUV>& poly, const std::vector<double>& dist) {
    std::vector<ContactUV> kept;
    kept.reserve(poly.size()+1);
    for (std::size_t i=0; i<poly.size(); ++i) {
        const auto j = (i+1)%poly.size();
        if (dist[i]>=0.) kept.push_back(poly[i]);
        if ((dist[i]>0. && dist[j]<0.) || (dist[i]<0. && dist[j]>0.)) {
            const double t = dist[i]/(dist[i]-dist[j]);
            const auto d = sub(poly[j],poly[i]);
            kept.push_back({poly[i].u+t*d.u,poly[i].v+t*d.v});
        }
    }
    poly.swap(kept);
}

// 翘曲面片的零间隙线通常是曲线。用顶点间隙的线性零点划分积分区，
// 两侧全部保留，再按真实曲面间隙判定闭合，避免漏掉仅角部压入的小区域。
void splitGap(const std::array<ContactUV,3>& x, const std::array<double,3>& d,
              std::vector<std::array<ContactUV,3>>& tris) {
    for (int i=0; i<3; ++i) {
        const int j = (i+1)%3, k = (i+2)%3;
        if (d[i]==0. || d[i]*d[j]>0. || d[i]*d[k]>0. || (d[j]==0. && d[k]==0.)) continue;
        const double u = d[i]/(d[i]-d[j]);
        const double v = d[i]/(d[i]-d[k]);
        const auto a = sub(x[j],x[i]), b = sub(x[k],x[i]);
        const ContactUV p{x[i].u+u*a.u,x[i].v+u*a.v};
        const ContactUV q{x[i].u+v*b.u,x[i].v+v*b.v};
        tris.push_back({x[i],p,q});
        tris.push_back({p,x[j],x[k]});
        tris.push_back({p,x[k],q});
        return;
    }
    tris.push_back(x);
}

// 三角形六点四次精度规则。前后三点分别由一个重心坐标轮换产生。
constexpr double outer = .816847572980459;
constexpr double inner = .108103018168070;

} // namespace

void SurfaceContact::visit(std::size_t id, const Box& box, std::size_t slave) {
    const auto& main = boxes_[id];
    for (int j=0; j<3; ++j)
        if (main.hi[j]<box.lo[j] || main.lo[j]>box.hi[j]) return;
    if (id>=main_.size()) {
        overlap(slave,main_[id-main_.size()]);
        return;
    }
    visit(2*id,box,slave);
    visit(2*id+1,box,slave);
}

void SurfaceContact::overlap(std::size_t id, const Face& main) {
    const Face& src = slave_[id];
    const Plane basis(src.pos,src.count);
    const Plane other(main.pos,main.count);
    // 投影方向与主面夹角至少 40°，排除近乎垂直的侧壁及背面。
    // 先按单位法线判别，不能用两个面片的面积之比代替夹角。
    constexpr double minSine = .6427876096865394;
    if (-src.side*main.side*dot(basis.n,other.n)<minSine) return;
    const FlatFace s(basis,src.pos,src.count), m(basis,main.pos,main.count);
    const double scale = s.turn(0);
    if (!(scale>0.)) throw std::runtime_error("folded secondary contact face");
    // 排除同向、侧立面。主面投影应单值，否则不能在同一区域重复积分。
    double turn = 0.;
    for (int i=0; i<m.count; ++i) turn+=m.turn(i);
    std::vector<ContactUV> poly(m.xy.begin(),m.xy.begin()+m.count);
    for (int i=0; i<s.count; ++i) {
        if (s.turn(i)<=0.) throw std::runtime_error("folded secondary contact face");
        const auto edge = sub(s.xy[(i+1)%s.count],s.xy[i]);
        std::vector<double> dist;
        for (const auto q : poly) dist.push_back(det(edge,sub(q,s.xy[i])));
        clip(poly,dist);
        if (poly.size()<3) return;
    }
    for (int i=0; i<m.count; ++i)
        if (m.turn(i)*turn<=0.) throw std::runtime_error("folded primary contact projection");

    const double reach = src.radius+main.radius;
    // 直接罚积分按零间隙线切分部分闭合面。Mortar 保留带符号间隙供弱式判定。
    std::vector<std::array<ContactUV,3>> tris;
    if (!weightedGap()) {
        std::vector<double> depths;
        bool flat = true;
        for (const auto q : poly)
            depths.push_back(reach+src.side*(s.height(s.shape(q))-m.height(m.shape(q))));
        for (int i=0; i<2; ++i) {
            const auto& f = i==0 ? s : m;
            if (f.count!=4) continue;
            const auto a = sub(f.xy[1],f.xy[0]), b = sub(f.xy[3],f.xy[0]), r = sub(f.xy[2],f.xy[0]);
            const double dz = (f.z[1]-f.z[0])*det(r,b)+(f.z[3]-f.z[0])*det(a,r);
            if (std::abs(f.z[2]-f.z[0]-dz/det(a,b))>1.e-10*std::sqrt(scale)) flat=false;
        }
        const auto range = std::minmax_element(depths.begin(),depths.end());
        if (*range.second>0. && *range.first<0.) {
            if (flat) {
                clip(poly,depths);
                if (poly.size()<3) return;
            } else {
                for (std::size_t i=1; i+1<poly.size(); ++i)
                    splitGap({poly[0],poly[i],poly[i+1]}, {depths[0],depths[i],depths[i+1]}, tris);
            }
        }
    }
    if (tris.empty()) {
        tris.reserve(poly.size()-2);
        for (std::size_t i=1; i+1<poly.size(); ++i)
            tris.push_back({poly[0],poly[i],poly[i+1]});
    }
    for (const auto& tri : tris) {
        const double area = .5*std::abs(det(sub(tri[1],tri[0]),sub(tri[2],tri[0])));
        if (area<=1.e-14*scale) continue;
        Patch patch{};
        if (trial_[id].patches.empty()) trial_[id].xy = s.xy;
        for (int j=0; j<3; ++j) patch.corners[j] = tri[j];
        for (int j=0; j<6; ++j) {
            const double a = j<3 ? outer : inner;
            ContactUV p{};
            for (int k=0; k<3; ++k) {
                const double w = k==j%3 ? a : .5*(1.-a);
                p.u += w*tri[k].u;
                p.v += w*tri[k].v;
            }
            Sample q;
            q.slave = &src;
            q.hit.face = &main;
            q.shape = s.shape(p);
            q.hit.shape = m.shape(p);
            q.area = area*(j<3 ? .109951743655322 : .223381589678011)*s.stretch(q.shape);
            const double gap = src.side*(m.height(q.hit.shape)-s.height(q.shape));
            q.hit.depth = reach-gap;
            for (int k=0; k<3; ++k) q.hit.normal[k] = -src.side*basis.n[k];
            if (gap<0. && !src.solid && !main.solid && reach>0.)
                throw std::runtime_error("surface contact crossed shell midsurface");
            if (-gap>std::max(src.pad,main.pad) && (src.solid||main.solid))
                throw std::runtime_error(name_+" excessive surface contact penetration");
            quad_.push_back(q);
        }
        trial_[id].patches.push_back(patch);
    }
}

// 在相同的从面材料坐标下查找历史。重叠分片未改变时精确复用旧积分点。
// 分片移动时以外三点线性重构弹性滑移，刚进入接触区域的点从零开始。
SurfaceContact::State SurfaceContact::history(std::size_t id, const Sample& q) const {
    if (old_.empty() || old_[id].patches.empty()) return {};
    // 先用材料形函数返回旧投影面，再求旧三角形的重心坐标。
    // 畸变四边形逆映射非仿射，直接在自然域内连直线会使静止时的摩擦历史漂移。
    const auto& prevFace = old_[id];
    ContactUV p{};
    for (int i=0; i<q.slave->count; ++i) {
        p.u += q.shape[i]*prevFace.xy[i].u;
        p.v += q.shape[i]*prevFace.xy[i].v;
    }
    for (const auto& patch : prevFace.patches) {
        const auto& x = patch.corners;
        const auto a = sub(x[1],x[0]), b = sub(x[2],x[0]), r = sub(p,x[0]);
        const double jac = det(a,b);
        if (jac==0.) continue;
        const double u = det(r,b)/jac, v = det(a,r)/jac;
        const double t[] = {1.-u-v,u,v};
        if (std::min({t[0],u,v})<-1.e-9) continue;
        for (int i=0; i<6; ++i) {
            const double l = i<3 ? outer : inner;
            if (std::abs(t[i%3]-l)+std::abs(t[(i+1)%3]-.5*(1.-l))<1.e-9) return patch.state[i];
        }
        State s;
        const double c = .5*(1.-outer);
        for (int i=0; i<3; ++i) {
            const double h = (t[i]-c)/(outer-c);
            const auto& prev = patch.state[i];
            s.speed += h*prev.speed;
            s.kt += h*prev.kt;
            for (int k=0; k<3; ++k) {
                s.slip[k] += h*prev.slip[k];
                s.normal[k] += h*prev.normal[k];
            }
        }
        s.kt = std::max(0.,s.kt);
        if (dot(s.normal,s.normal)>1.e-12) unit(s.normal);
        return s;
    }
    return {};
}
} // namespace DGFEM
