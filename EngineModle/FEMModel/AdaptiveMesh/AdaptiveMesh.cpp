#include "AdaptiveMesh.h"
#include "../FemModle.h"
#include "Core/Element.h"
#include "Core/Node.h"
#include "Core/Part.h"
#include "Core/Reader_KeyFile.h"
#include <cmath>
#include <iostream>

#include <algorithm>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace DGFEM {

namespace {

bool geometry(const Element&, double);
bool needsRefine(const FemModle&, const Element&);
std::size_t appendFill(FemModle&, std::vector<Element*>&, double, const std::set<std::size_t>&);
bool recheck(const FemModle&, const Element&, const AdaptConfig&);
struct EdgeUse {
    Element* elem = nullptr; // 使用该边的单元
    int edge = -1;          // 单元的局部边号
    int start = 0;          // 按局部绕向取边起点的全局节点号
};

} // namespace

void AdaptConfig::writeInp(std::ostream& out) const {
    // 局部流固定小数点格式，避免改变调用方的精度和区域设置。
    std::ostringstream block;
    block.imbue(std::locale::classic());
    block << std::setprecision(std::numeric_limits<double>::max_digits10);
    block << "*DGFEM ADAPTIVITY, INSTANCE=" << instName << ", ELSET=" << elset;
    if (!stepName.empty()) block << ", STEP=" << stepName;
    block << "\nFREQUENCY, " << freq << "\nMAX LEVEL, " << maxLevel << '\n';
    for (const AdaptRule& rule : refine)
        block << "CRITERION, " << rule.method << ", " << rule.value << '\n';
    if (jacRatio) block << "CRITERION, JACOBIAN RATIO, " << *jacRatio << '\n';
    for (const AdaptRule& rule : coarsen)
        block << "COARSEN THRESHOLD, " << rule.method << ", " << rule.value << '\n';
    out << block.str();
}

AdaptiveMesh::AdaptiveMesh(MeshAdaptivityOptions options) : options_(options) {}

void AdaptiveMesh::buildEdges(Part& part) const {
    if (!part.instance())
        throw std::invalid_argument("Adaptive edge adjacency requires an instance Part");
    part.edgeReady_ = false;

    // 用两个端点的全局编号定位共边，端点排序只用于查找。
    std::map<std::pair<int, int>, std::array<EdgeUse, 2>> edges;
    for (Element* elem : part.elements()) {
        if (!elem->meshActive() || elem->category() != Element::Category::Shell) continue;
        const int count = elem->numNodes();
        if (!elem->topologyBound() || elem->globalElementId() == 0 ||
            elem->edgeNeighbors().size() != count * Element::kNeighborsPerEdge) {
            throw std::invalid_argument("Cannot build initial adaptive adjacency for shell " +
                                        std::to_string(elem->getId()) + " in Part " + part.name());
        }
        for (const Node* node : elem->nodes()) {
            if (!node || node->part() != &part || !node->meshActive())
                throw std::invalid_argument("Cannot build initial adaptive adjacency for shell " +
                                            std::to_string(elem->getId()) +
                                            " with an inactive or foreign node in Part " + part.name());
        }
        for (int edge = 0; edge < count; ++edge) {
            const int first = elem->nodeId(edge);
            const int last = elem->nodeId((edge + 1) % count);
            if (first == last)
                throw std::invalid_argument("Shell has a collapsed edge in Part " + part.name());

            auto& uses = edges[std::minmax(first, last)];
            const EdgeUse use{elem, edge, first};
            if (!uses[0].elem) {
                uses[0] = use;
            } else {
                if (uses[0].elem == elem || uses[1].elem)
                    throw std::invalid_argument("Invalid shared shell edge in Part " + part.name());
                uses[1] = use;
            }
        }
    }

    // 全部边通过检查后再写回。初始同级邻居写入每条边的第一个槽位。
    for (Element* elem : part.elements())
        std::fill(elem->edgeAdj_.begin(), elem->edgeAdj_.end(), Element::EdgeNeighbor{});
    for (const auto& [ends, uses] : edges) {
        const auto& first = uses[0];
        const auto& other = uses[1];
        if (!other.elem) continue;

        const bool rev = first.start != other.start;
        const auto firstSlot = first.edge * Element::kNeighborsPerEdge;
        const auto otherSlot = other.edge * Element::kNeighborsPerEdge;
        first.elem->edgeAdj_[firstSlot] = {other.elem->globalElementId(), other.edge, -1, rev};
        other.elem->edgeAdj_[otherSlot] = {first.elem->globalElementId(), first.edge, -1, rev};
    }
    part.edgeReady_ = true;
}

namespace {

bool near(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::abs(a-b)<=1.e-10+1.e-7*std::max(std::abs(a),std::abs(b));
}


// 局部坐标插值后交由实例定位，不能再对已装配的坐标重复旋转和平移。
Node* interpolate(FemModle& model, Part& part, Node* dst, int& label,
                  const Element& parent, const std::vector<Node*>& src) {
    const double w = 1./src.size();
    std::array<double,3> x{};
    double h = 0.;
    for (auto* n : src) {
        for (int j=0; j<3; ++j) x[j] += w*n->inputCoordinates()[j];
        if (n->nodalThickness().has_value()!=src.front()->nodalThickness().has_value())
            throw std::runtime_error("incomplete thickness on adaptive edge");
        h += w*n->nodalThickness().value_or(0.);
    }
    if (!dst) {
        if (label==std::numeric_limits<int>::max()) throw std::overflow_error("node label exhausted");
        Node::DofMask mask;
        for (int j=0; j<6; ++j) mask.set(j);
        dst = model.addAdaptiveNode(part,++label,x,mask);
        dst->setPart(&part);
        if (h>0.) dst->setNodalThickness(h);
    }
    parent.mapNode(*dst,src);
    return dst;
}

struct Balance {
    double mass = 0., trans = 0., spin = 0.;
    std::array<double,3> lin{}, ang{};
};

Balance balance(const Part& part) {
    Balance val;
    for (const Node* n : part.nodes()) {
        if (!n->meshActive()) continue;
        val.mass += n->dofMass(0);
        const auto x = n->currentCoords();
        for (int i=0; i<3; ++i) {
            const int j=(i+1)%3, k=(i+2)%3;
            const double p=n->dofMass(i)*n->vel(i);
            const double l=n->dofMass(i+3)*n->vel(i+3);
            val.lin[i] += p;
            val.ang[i] += l + x[j]*n->dofMass(k)*n->vel(k)-x[k]*n->dofMass(j)*n->vel(j);
            val.trans += .5*p*n->vel(i);
            val.spin += .5*l*n->vel(i+3);
        }
    }
    return val;
}


// 求解惯量矩阵，得到修正角动量所需的角速度增量。
std::array<double,3> rotationRate(std::array<std::array<double,3>,3> mat,
                                  std::array<double,3> rhs) {
    for (int i=0;i<3;++i) {
        const double d=mat[i][i];
        if (!(d>0.)) throw std::runtime_error("singular patch inertia");
        for (int j=i;j<3;++j) mat[i][j]/=d;
        rhs[i]/=d;
        for (int k=0;k<3;++k) {
            if (k==i) continue;
            const double w=mat[k][i];
            for (int j=i;j<3;++j) mat[k][j]-=w*mat[i][j];
            rhs[k]-=w*rhs[i];
        }
    }
    return rhs;
}

std::array<double,3> moment(const std::array<double,3>& x, const std::array<double,3>& v) {
    return {x[1]*v[2]-x[2]*v[1],x[2]*v[0]-x[0]*v[2],x[0]*v[1]-x[1]*v[0]};
}

void projectVel(FemModle& m, const Part& part, const Balance& before,
                const std::vector<const Element*>& changed,
                const std::vector<AdaptiveMesh::HangNode>& rows) {
    const auto now=balance(part);
    std::set<int> fixed, ids;
    for (const auto& row : rows)
        fixed.insert(row.masters.begin(),row.masters.end());
    for (const auto* el : changed)
        if (el->meshActive()) ids.insert(el->nodeIds().begin(),el->nodeIds().end());
    std::vector<Node*> free;
    double mass=0.;
    std::array<double,3> center{};
    for (int id : ids) {
        Node* n=m.findNode(id);
        if (n->hanging() || fixed.count(id)) continue;
        bool locked=false;
        for (int i=0;i<6;++i)
            if (n->solveDof(i)<1 || m.nodeBC(n->solveDof(i)-1)) locked=true;
        if (locked) continue;
        free.push_back(n);
        const double w=n->dofMass(0);
        mass+=w;
        const auto x=n->currentCoords();
        for (int i=0;i<3;++i) center[i]+=w*x[i];
    }
    if (!(mass>0.)) return;
    // 只修正自由节点的刚体运动，保留插值产生的相对变形速度。
    std::array<double,3> dp{};
    for (int i=0;i<3;++i) {
        center[i]/=mass;
        dp[i]=before.lin[i]-now.lin[i];
    }
    std::array<std::array<double,3>,3> mat{};
    for (const Node* n : free) {
        auto x=n->currentCoords();
        for (int i=0;i<3;++i) x[i]-=center[i];
        const double w=n->dofMass(0);
        for (int i=0;i<3;++i) {
            mat[i][i]+=n->dofMass(i+3)+w*(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
            for (int j=0;j<3;++j) mat[i][j]-=w*x[i]*x[j];
        }
    }
    // 扣除平动修正相对于全局原点产生的角动量。
    const auto offset=moment(center,dp);
    std::array<double,3> dl{};
    for (int i=0;i<3;++i) dl[i]=before.ang[i]-now.ang[i]-offset[i];
    const auto omega=rotationRate(mat,dl);
    for (auto* n : free) {
        auto x=n->currentCoords();
        for (int i=0;i<3;++i) x[i]-=center[i];
        const auto dv=moment(omega,x);
        for (int i=0;i<3;++i) {
            n->setVel(i,n->vel(i)+dp[i]/mass+dv[i]);
            n->setVel(i+3,n->vel(i+3)+omega[i]);
        }
    }
}


// 细化和粗化都检查质量与动量，动能差仅作诊断。
void verify(const Balance& a, const Balance& b) {
    if (!near(a.mass,b.mass))
        throw std::runtime_error("mass mismatch");
    for (int i=0; i<3; ++i)
        if (!near(a.lin[i],b.lin[i]) || !near(a.ang[i],b.ang[i]))
            throw std::runtime_error("momentum mismatch");
}
} // namespace

void AdaptiveMesh::split(FemModle& model, Element& p, int& nid, int& eid) {
    Part& part = *p.part();
    const bool reuse = p.childIds_[0]!=0;
    std::array<Node*,4> mid{};
    for (int i=0; i<4; ++i) {
        Node* a=p.node(i);
        Node* b=p.node((i+1)%4);
        const std::pair<int,int> key = std::minmax(a->getId(),b->getId());
        int& id = midIds_[key];
        mid[i]=id ? model.findNode(id) : nullptr;
        if (!mid[i] || !mid[i]->meshActive())
            mid[i]=interpolate(model,part,mid[i],nid,p,{a,b});
        id=mid[i]->getId();
        mid[i]->origin_.endIds={key.first,key.second};
    }
    Node* center = reuse ? model.elemById(p.childIds_[0]).node(2) : nullptr;
    center=interpolate(model,part,center,nid,p,p.nodes());
    center->origin_.parentId=p.globalElementId();
    if (reuse) return;

    // 子单元始终按母单元的参数方向排列，截面基底不会随象限旋转。
    const std::array<Node*,9> grid{p.node(0),mid[0],p.node(1),mid[3],center,mid[1],p.node(3),mid[2],p.node(2)};
    constexpr int start[4]={0,1,4,3};
    for (int i=0; i<4; ++i) {
        std::vector<Node*> nodes;
        std::vector<int> ids;
        for (int d : {0,1,4,3}) {
            Node* n=grid[start[i]+d];
            nodes.push_back(n);
            ids.push_back(n->getId());
        }
        if (eid==std::numeric_limits<int>::max()) throw std::overflow_error("element label exhausted");
        auto child=p.makeChild(++eid,ids);
        if (!child) throw std::logic_error("missing adaptive child");
        child->setNodePointers(nodes);
        child->setSection(p.section());
        child->level_=p.level()+1;
        child->parentId_=p.globalElementId();
        child->active_=false;
        Element& c=part.addElement(std::move(child));
        p.childIds_[i]=c.globalElementId();
        for (auto* n : nodes) n->addElement(&c);
        c.initializeIntegrationPoints(*p.section()->material());
    }
}

void AdaptiveMesh::switchSet(FemModle& model, Element& p, bool grow) {
    std::vector<const Element*> family;
    for (auto id : p.childIds_) {
        Element& c=model.elemById(id);
        if (c.parentId()!=p.globalElementId() || c.meshActive()==grow || c.level()!=p.level()+1 ||
            c.part()!=p.part() || std::find(family.begin(),family.end(),&c)!=family.end())
            throw std::logic_error("invalid adaptive family");
        family.push_back(&c);
    }
    // 映射在切换激活状态前完成。具体单元决定积分点布局和可回投条件。
    if (grow) {
        for (auto id : p.childIds_) model.elemById(id).mapRefine(p);
    } else {
        p.mapCoarsen(family);
    }
    model.setMeshActive(p,!grow);
    for (auto id : p.childIds_) model.setMeshActive(model.elemById(id),grow);
}

void AdaptiveMesh::refresh(FemModle& model, Part& part) {
    part.bindNodes();
    for (Node* n : part.nodes()) {
        if (!n->origin().parentId && !n->origin().endIds[0]) continue;
        bool used=false;
        for (const Element* el : n->elements()) if (el->meshActive()) used=true;
        model.setMeshActive(*n,used);
    }
    part.coarseIds_.clear();
    for (Element* el : part.elements()) {
        if (el->meshActive() || !el->childIds()[0]) continue;
        bool full=true;
        for (auto id : el->childIds()) if (!model.elemById(id).meshActive()) full=false;
        if (full) part.coarseIds_.insert(el->globalElementId());
    }
    buildEdges(part);
}

// 单线程增量边界内试提交。保留旧布局和历史节点，任一后验检查失败都恢复原状态。
const Element* AdaptiveMesh::change(FemModle& m, const Step& step, Part& part,
                                    std::vector<Element*>& batch, bool grow, const AdaptConfig& cfg,
                                    const std::set<std::size_t>& allowed, std::size_t standard) {
    const auto before=balance(part);
    const auto nElem=part.elements_.size(), nNode=part.nodeStore_.size();
    const auto total=m.elements().size();
    const int last=m.lastNode_;
    const bool massReady=m.massReady_;
    const auto* oldBc=m.bcStep_;
    const auto* oldLoad=m.loadStep_;
    auto dofs=m.dofManager_;
    auto bcs=m.stepBCs_;
    auto loads=m.boundLoads_;
    auto mids=midIds_;
    auto hanging=hangNodes_;
    auto groups=part.coarseIds_;
    auto view=part.nodes_;
    auto declared=part.declaredNodes_;
    auto index=part.declaredNodeIndex_;
    auto labels=part.declaredNodesByInputId_;
    auto ids=part.elementIndex_;
    auto lookup=m.globalToLocalId_;
    std::vector<Node> saved;
    for (auto* n : m.nodes()) saved.push_back(*n);
    std::vector<std::array<std::size_t,4>> kids;
    std::vector<bool> flags;
    std::vector<std::pair<Element*,std::array<double,2>>> shear;
    std::vector<std::vector<Element::EdgeNeighbor>> edges;
    std::vector<std::unique_ptr<MaterialPointState>> points;
    int nid=0, eid=0;
    for (const auto* n : part.declaredNodes()) nid=std::max(nid,n->externalId());
    for (Element* el : part.elements()) {
        shear.emplace_back(el,el->shearRef_);
        eid=std::max(eid,el->getId());
        kids.push_back(el->childIds());
        flags.push_back(el->meshActive());
        edges.push_back(el->edgeNeighbors());
        for (const auto* pt : el->integrationPoints()) points.push_back(pt->makeTrial());
    }
    std::size_t count = 0; // 本次事务内实际尝试切换的父单元总数
    std::size_t blocked = 0; // 补细未通过几何或 2:1 依赖检查的次数
    // 保留换网格前的面片、指针和接触输出，事务失败时一并还原。
    ContactManager oldContact = std::move(m.contact_);
    try {
        std::vector<const Element*> changed;
        // 先完成标准细化和 2:1 平衡，再用实际生成的两个半边逐轮检查包围。
        // 同一增量只划分原有活动叶单元。所有轮次共用一次状态快照和质量更新。
        while (count < batch.size()) {
            // 固定本轮末尾，后续追加的单元只在下一轮处理，已处理的父单元不重复划分。
            const auto end = batch.size();
            while (count < end) {
                Element* p = batch[count++];
                if (grow) split(m,*p,nid,eid);
                switchSet(m,*p,grow);
                changed.push_back(p);
                for (auto id : p->childIds()) changed.push_back(&m.elemById(id));
            }
            refresh(m,part);
            interfaces(m,part);
            if (!grow) break;
            blocked += appendFill(m,batch,cfg.jacRatio.value_or(0.),allowed);
        }
        motion(m,false);
        motion(m,true);
        for (const auto* el : changed) {
            if (!el->meshActive()) continue;
            if (!geometry(*el,cfg.jacRatio.value_or(0.)))
                throw std::runtime_error("candidate failed surface Jacobian check");
            if (!grow && needsRefine(m, *el))
                throw std::runtime_error("coarsening would leave a coarse element surrounded by finer edges");
            if (!grow && !recheck(m,*el,cfg))
                throw std::runtime_error("coarse state violates refinement or interface criteria");
        }
        m.buildAdaptiveDofs();
        m.updateMass(changed);
        // Rebind model-level boundary/load/contact views only after topology,
        // active DOFs and mass have all been committed.
        m.rebindMeshDependentInteractions(step);
        projectVel(m,part,before,changed,hangNodes_);
        const auto after=balance(part);
        verify(before,after);
        const double dKE=(after.trans-before.trans)+(after.spin-before.spin);
        TimeControl trial=m.timeControl().forceClock();
        const Element& next=m.getForce(step,&trial);
        // P29 当前验证网格切换。换网格虚功验收留到力学一致性验证阶段。
        if (trial.currentTime()<trial.totalTime() && !(trial.currentTime()+trial.nextDt()>trial.currentTime()))
            throw std::runtime_error("adaptive time step cannot advance");
        m.calcAccel();
        // 换网格时刻没有新的半步。偏置项与零增量内力使用同一整步状态。
        if (!hangNodes_.empty()) enforce(m,false);
        m.timeControl().setDt(trial.dt(),trial.rawDt());
        ++version_;
        std::cout << "[AMR] version=" << version_ << " instance=" << part.instance()->name()
                  << (grow ? " refine=" : " coarsen=") << count;
        if (grow) std::cout << " firstBatch=" << standard << " added=" << count-standard
                            << " blockedAttempts=" << blocked;
        std::cout << " hanging=" << hangNodes_.size() << " dKE=" << dKE << '\n';
        return &next;
    } catch (const std::exception& err) {
        m.contact_ = std::move(oldContact);
        for (std::size_t i=0;i<saved.size();++i) *m.nodes_[i]=std::move(saved[i]);
        for (auto& row : shear) row.first->shearRef_=row.second;
        for (auto& pt : points) pt->element()->integrationPoint(pt->localIndex())->commitTrial(*pt);
        for (std::size_t i=0;i<nElem;++i) {
            auto* el=part.elements_[i];
            el->childIds_=kids[i];
            el->active_=flags[i];
            el->edgeAdj_.swap(edges[i]);
        }
        m.elementPtrs_.resize(total);
        m.elementLocations_.resize(total);
        m.nodes_.resize(saved.size());
        m.lastNode_=last;
        m.globalToLocalId_.swap(lookup);
        part.elements_.resize(nElem);
        part.elementStore_.resize(nElem);
        part.elementIndex_.swap(ids);
        part.nodes_.swap(view);
        part.declaredNodes_.swap(declared);
        part.declaredNodeIndex_.swap(index);
        part.declaredNodesByInputId_.swap(labels);
        part.nodeStore_.resize(nNode);
        part.massAdj_.clear();
        part.massAdjOk_=false;
        part.edgeReady_=true;
        part.coarseIds_.swap(groups);
        midIds_.swap(mids);
        hangNodes_.swap(hanging);
        m.dofManager_=std::move(dofs);
        m.stepBCs_.swap(bcs);
        m.massReady_=massReady;
        m.bcStep_=oldBc;
        m.boundLoads_.swap(loads);
        m.loadStep_=oldLoad;
        if (++rejects_<=5 || rejects_%1000==0)
            std::cerr << "[AMR] rollback " << part.name()
                      << (grow ? " refine=" : " coarsen=") << count
                      << " reason=" << err.what() << '\n';
        return nullptr;
    }
}


} // namespace DGFEM


namespace DGFEM {
namespace {

// 返回未归一化面积向量。局部边的中点用于二面角，角点和中心用于几何验收。
std::array<double,3> normalAt(const Element& el, double r, double s, bool now) {
    const double dr[4] = {s-1,1-s,1+s,-1-s};
    const double ds[4] = {r-1,-1-r,1+r,1-r};
    std::array<double,3> a{}, b{};
    for (int i=0; i<4; ++i) {
        const Node* n = el.node(i);
        std::array<double,3> x{n->x(),n->y(),n->z()};
        if (now) x = n->currentCoords();
        for (int j=0; j<3; ++j) {
            a[j] += .25*dr[i]*x[j];
            b[j] += .25*ds[i]*x[j];
        }
    }
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

double inner(const std::array<double,3>& a, const std::array<double,3>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];

}

double angle(const Element& a, int i, const Element& b, int j, int half, bool now) {
    constexpr int r[] = {0,1,0,-1}, s[] = {-1,0,1,0};
    const double d=half==0 ? -.5 : .5;
    const double da=a.level()<b.level() ? d : 0.;
    const double db=b.level()<a.level() ? d : 0.;
    const auto u = normalAt(a,r[i]-s[i]*da,s[i]+r[i]*da,now);
    const auto v = normalAt(b,r[j]-s[j]*db,s[j]+r[j]*db,now);
    const double den = std::sqrt(inner(u,u)*inner(v,v));
    if (!(den>0.) || !std::isfinite(den)) throw std::runtime_error("invalid adaptive edge normal");
    return std::acos(std::clamp(inner(u,v)/den,-1.,1.))*57.29577951308232;
}

bool geometry(const Element& el, double limit) {
    const auto ref = normalAt(el,0,0,false);
    const auto cur = normalAt(el,0,0,true);
    for (int r=-1; r<=1; ++r) {
        for (int s=-1; s<=1; ++s) {
            const auto a = normalAt(el,r,s,false);
            const auto b = normalAt(el,r,s,true);
            if (!(inner(a,ref)>0.) || !(inner(b,cur)>0.)) return false;
            const double ratio = std::sqrt(inner(b,b)/inner(a,a));
            if (!std::isfinite(ratio) || ratio<limit) return false;
        }
    }
    return true;
}

struct Sample {
    double bend = -1.; // 无内边时没有角度采样
    double thick = 0.; // 整层厚度相对变化
    double mises = 0.; // 截面点最大值
    double peeq = -1.; // 弹性材料无此历史量
};

Sample measure(const FemModle& model, const Element& el) {
    Sample val;
    if (!el.integrationPointsValid() || !el.materialPointCount())
        throw std::runtime_error("missing S4R material state");
    double ratio = 0.;
    for (const auto* pt : el.integrationPoints()) {
        const std::array<double,3> sig{pt->stress(0),pt->stress(1),pt->stress(2)};
        const double vm = pt->vonMises();
        const auto eq = pt->equivalentPlasticStrain();
        if (!std::isfinite(vm) || (eq && !std::isfinite(*eq)))
            throw std::runtime_error("invalid adaptive stress or PEEQ");
        val.mises = std::max(val.mises,vm);
        if (eq) val.peeq = std::max(val.peeq,*eq);
        ratio += .5*pt->weight()*std::exp(pt->material()->thicknessLogStrain(sig,*pt));
    }
    if (!std::isfinite(ratio) || ratio<=0.) throw std::runtime_error("invalid thickness ratio");
    val.thick = std::abs(ratio-1.);
    for (int k=0; k<8; ++k) {
        const auto& adj = el.edgeNeighbors().at(k);
        if (!adj.elementId) continue;
        const auto& other = model.elemById(adj.elementId);
        const double old = angle(el,k/2,other,adj.edgeIndex,adj.coarseHalf,false);
        const double now = angle(el,k/2,other,adj.edgeIndex,adj.coarseHalf,true);
        val.bend = std::max(val.bend,std::abs(now-old));
    }
    return val;
}

bool triggered(const Sample& v, const AdaptConfig& cfg) {
    for (const auto& rule : cfg.refine) {
        if (rule.method=="ANGLE CHANGE" && v.bend>=0. && v.bend>=rule.value) return true;
        if (rule.method=="THICKNESS CHANGE" && v.thick>=rule.value) return true;
        if (rule.method=="MAX IP MISES" && v.mises>=rule.value) return true;
        if (rule.method=="MAX IP PEEQ") {
            if (v.peeq<0.) throw std::runtime_error("PEEQ criterion requires plastic history");
            if (v.peeq>=rule.value) return true;
        }
    }
    return false;
}

bool mergeOK(const std::array<Sample,4>& group, const AdaptConfig& cfg) {
    if (cfg.coarsen.empty()) return false;
    for (const auto& rule : cfg.coarsen) {
        double lo = std::numeric_limits<double>::max(), hi = 0.;
        for (const auto& v : group) {
            if (rule.method=="ANGLE CHANGE" && (v.bend<0. || v.bend>rule.value)) return false;
            if (rule.method=="THICKNESS CHANGE" && v.thick>rule.value) return false;
            const double x = rule.method=="PEEQ JUMP" ? v.peeq : v.mises;
            if (rule.method=="PEEQ JUMP" && x<0.) return false;
            lo = std::min(lo,x);
            hi = std::max(hi,x);
        }
        if ((rule.method=="STRESS JUMP" || rule.method=="PEEQ JUMP") && hi-lo>rule.value)
            return false;
    }
    return true;
}

// 一条完整粗边必须由两个不同的活动细单元覆盖，半条边不计。
bool needsRefine(const FemModle& model, const Element& el) {
    const int nEdge = el.numNodes();
    if (el.category() != Element::Category::Shell || (nEdge != 3 && nEdge != 4)) return false;
    const auto& slots = el.edgeNeighbors();
    const int finer = el.level() + 1;
    const int minimum = nEdge - 1; // 四边形至少三条边，三角形至少两条边。
    int covered = 0;
    for (int i = 0; i < nEdge; ++i) {
        const auto& first = slots.at(i * Element::kNeighborsPerEdge);
        const auto& last = slots.at(i * Element::kNeighborsPerEdge + 1);
        if (!first.elementId || !last.elementId || first.elementId == last.elementId) continue;
        const auto& a = model.elemById(first.elementId);
        const auto& b = model.elemById(last.elementId);
        if (!a.meshActive() || !b.meshActive() || a.level() != finer || b.level() != finer) continue;
        if (++covered >= minimum) return true;
    }
    return false;
}

// 先沿严格降级的共边检查 2:1 依赖。某条链无法补细时，只跳过依赖它的候选。
bool canSplit(const FemModle& model, const Element& el, double limit,
              const std::set<std::size_t>& allowed, std::map<std::size_t,bool>& checked) {
    const auto id = el.globalElementId();
    if (!allowed.count(id)) return false;
    const auto it = checked.find(id);
    if (it != checked.end()) return it->second;
    bool ok = geometry(el, limit);
    for (const auto& edge : el.edgeNeighbors()) {
        if (!ok) break;
        if (!edge.elementId) continue;
        const auto& nb = model.elemById(edge.elementId);
        if (nb.type() != "S4R" || !nb.meshActive()) ok = false;
        else if (nb.level() < el.level()) ok = canSplit(model, nb, limit, allowed, checked);
    }
    checked.emplace(id, ok);
    return ok;
}

// 每轮仅追加维持 2:1 所需的低一级邻居，包围判据留给更新后的拓扑。
std::size_t balanceBatch(FemModle& model, std::vector<Element*>& wave, double limit,
                         const std::set<std::size_t>& allowed) {
    std::set<std::size_t> marked;
    std::map<std::size_t,bool> checked;
    std::vector<Element*> seeds;
    seeds.swap(wave);
    for (auto* el : seeds) {
        if (!canSplit(model,*el,limit,allowed,checked)) continue;
        marked.insert(el->globalElementId());
        wave.push_back(el);
    }
    const auto rejected = seeds.size() - wave.size();
    for (std::size_t k=0; k<wave.size(); ++k) {
        const auto& el = *wave[k];
        for (const auto& adj : el.edgeNeighbors()) {
            if (!adj.elementId || marked.count(adj.elementId)) continue;
            auto& other = model.elemById(adj.elementId);
            if (other.level() >= el.level()) continue;
            marked.insert(adj.elementId);
            wave.push_back(&other);
        }
    }
    return rejected;
}

// 隐式包围规则无须 INP 配置。已划分的父单元处于休眠状态，不会再次入队。
// allowed 仅含本次检测开始时区域内未达等级上限的活动叶单元。
std::size_t appendFill(FemModle& model, std::vector<Element*>& queue, double limit,
                       const std::set<std::size_t>& allowed) {
    std::vector<Element*> fill;
    for (auto id : allowed) {
        auto& el = model.elemById(id);
        if (el.meshActive() && needsRefine(model,el)) fill.push_back(&el);
    }
    if (fill.empty()) return 0;
    const auto rejected = balanceBatch(model,fill,limit,allowed);
    queue.insert(queue.end(),fill.begin(),fill.end());
    return rejected;
}

bool recheck(const FemModle& model, const Element& el, const AdaptConfig& cfg) {
    const auto val=measure(model,el);
    if (triggered(val,cfg)) return false;
    for (const auto& edge : el.edgeNeighbors()) {
        if (!edge.elementId) continue;
        const auto& other=model.elemById(edge.elementId);
        const auto nb=measure(model,other);
        for (const auto& rule : cfg.coarsen) {
            if (rule.method=="STRESS JUMP" && std::abs(val.mises-nb.mises)>rule.value) return false;
            if (rule.method=="PEEQ JUMP" && (nb.peeq<0. || std::abs(val.peeq-nb.peeq)>rule.value)) return false;
            if (rule.method=="ANGLE CHANGE" && val.bend>rule.value) return false;
        }
    }
    return true;
}

} // namespace

const Element* AdaptiveMesh::advance(FemModle& model, const Step& step) {
    const int inc = model.timeControl().stepCount()+1;
    const Element* crit = nullptr;
    for (const auto& cfg : model.adaptCfg()) {
        if (!cfg.enabled || inc%cfg.freq) continue;
        if (!cfg.stepName.empty() && Reader_KeyFile::labelKey(cfg.stepName)!=Reader_KeyFile::labelKey(step.name())) continue;
        Part& part = *model.assembly().findInstance(cfg.instName)->part();
        if (!part.edgeReady()) throw std::logic_error("stale adaptive adjacency");
        const auto* set = part.findElementSet(cfg.elset);
        std::set<int> roots;
        for (const auto& mem : set->members()) roots.insert(mem.id);
        std::set<std::size_t> allowed;
        std::map<std::size_t,Sample> vals;
        std::vector<Element*> refine, coarse;
        std::set<std::size_t> parents;
        const double limit = cfg.jacRatio.value_or(0.);
        bool valid = true;
        // 同一活动拓扑上判断。达到最大层的细化触发仍阻止粗化。
        for (Element* el : part.elements()) {
            if (!el->meshActive()) continue;
            Element* root = el;
            while (root->parentId()) root = &model.elemById(root->parentId());
            if (!roots.count(root->getId())) continue;
            if (el->level()<cfg.maxLevel) allowed.insert(el->globalElementId());
            const auto val = measure(model,*el);
            if (triggered(val,cfg)) {
                if (el->level()<cfg.maxLevel) refine.push_back(el);
                continue;
            }
            if (!el->parentId()) continue;
            parents.insert(el->parentId());
            vals.emplace(el->globalElementId(),val);
        }
        for (auto id : parents) {
            if (!part.coarseIds().count(id)) continue;
            Element& p = model.elemById(id);
            std::array<Sample,4> group;
            bool full = !p.meshActive();
            for (int i=0; i<4 && full; ++i) {
                const auto kid = p.childIds()[i];
                full = vals.count(kid) && model.elemById(kid).parentId()==id;
                if (full) group[i]=vals.at(kid);
            }
            if (full && mergeOK(group,cfg) && geometry(p,limit)) coarse.push_back(&p);
        }
        auto rejected = balanceBatch(model,refine,limit,allowed);
        const auto standard = refine.size(); // 用户判据及其 2:1 平衡，不含隐式补细
        // 本轮没有可执行的标准细化时，也检查已有网格中的包围单元。
        if (refine.empty()) rejected += appendFill(model,refine,limit,allowed);
        if (rejected && (++rejects_ <= 5 || rejects_%1000 == 0))
            std::cerr << "[AMR] " << cfg.instName << " rejected: refine="
                      << rejected << " reason=level or geometry\n";
        if (rejected && refine.empty()) continue;
        const bool grow = !refine.empty();
        auto& batch = grow ? refine : coarse;
        if (inc==cfg.freq)
            std::cout << "[AMR] instance=" << cfg.instName
                      << " refine=" << refine.size() << " coarsen=" << coarse.size() << '\n';
        if (batch.empty()) continue;

        // 检查最终边级差。不能在未授权区域或未到期的区域擅自补细。
        std::set<std::size_t> affected;
        for (const Element* el : batch) {
            if (grow) affected.insert(el->globalElementId());
            else affected.insert(el->childIds().begin(),el->childIds().end());
        }
        for (auto id : affected) {
            const Element& el=model.elemById(id);
            for (const auto& adj : el.edgeNeighbors()) {
                if (!adj.elementId || affected.count(adj.elementId)) continue;
                const Element& other=model.elemById(adj.elementId);
                if (other.type()!="S4R" || std::abs(el.level()+(grow ? 1 : -1)-other.level())>1)
                    valid=false;
            }
        }
        if (!valid) {
            if (++rejects_<=5 || rejects_%1000==0) {
                std::cerr << "[AMR] " << cfg.instName
                          << " rejected: " << (grow ? "refine=" : "coarsen=") << batch.size()
                          << " reason=level or geometry" << '\n';
            }
            continue;
        }
        const Element* next = change(model,step,part,batch,grow,cfg,allowed,standard);
        if (next) crit=next;
    }
    return crit;
}

} // namespace DGFEM

