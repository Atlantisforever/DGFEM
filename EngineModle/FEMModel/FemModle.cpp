#include "FemModle.h"

#include "../../Boundary/BoundaryCondition.h"
#include "../../Boundary/Load.h"
#include "../../Core/Section.h"
#include "../../Materials/MaterialType/ElasticMaterial.h"
#include "../../Element/Solid/2D/Q4.h"
#include "../../Reader/Abaqus_Reader.h"
#include "../../Solvers/Solvers.h"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <memory>
#include <stdexcept>

namespace DGFEM {

FemModle::FemModle() : output_("out/vtk") {}

FemModle::FemModle(std::string name) : name_(std::move(name)), output_("out/vtk") {}

// ---------------- 流程 ----------------

bool FemModle::loadFromInp(const std::string& path) {
    Abaqus_Reader reader;
    if (!reader.read(path, *this)) return false;
    if (!reader.unknownKeywords().empty())
        std::cout << "[FemModle] " << reader.unknownKeywords().size()
                  << " unsupported keyword block(s) kept in warning log\n";
    // 模型名：优先取 inp 的 *HEADING 标题；无标题时回退为文件名（去扩展名）
    if (name().empty()) {
        const std::string stem = std::filesystem::path(path).stem().string();
        if (!stem.empty()) setName(stem);
    }
    return true;
}

void FemModle::buildDemoPlate(int nx, int ny, double lx, double ly) {
    setName("DemoPlate");

    // 节点（行优先编号）
    auto nid = [nx](int i, int j) { return j * (nx + 1) + i + 1; };
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i)
            addNode(nid(i, j), lx * i / nx, ly * j / ny);

    // Part：单元由 Part 拥有，这里只保留跨 Part 的汇总索引
    Part& part = createPart("PART-PLATE");

    // Q4 单元
    int eid = 1;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            part.addElement(std::make_unique<Q4>(
                eid++, std::vector<int>{nid(i, j), nid(i + 1, j),
                                        nid(i + 1, j + 1), nid(i, j + 1)}));

    // 集合
    auto& all = createElementSet("ALL");
    for (int e = 1; e < eid; ++e) all.add(e);
    auto& left = createNodeSet("LEFT");
    auto& right = createNodeSet("RIGHT");
    for (int j = 0; j <= ny; ++j) {
        left.add(nid(0, j));
        right.add(nid(nx, j));
    }

    // 材料 + 截面
    auto mat = std::make_unique<ElasticMaterial>("STEEL", 2.1e11, 0.3);
    mat->setDensity(7800.0);
    addMaterial(std::move(mat));
    addSection(std::make_unique<SolidSection>("ALL", "STEEL", 0.01));

    // 边界与载荷
    addBoundaryCondition(std::make_unique<DisplacementBC>("LEFT", 1, 2, 0.0));
    addLoad(std::make_unique<ConcentratedLoad>("RIGHT", 1, 1.0e6));

    // 分析步：显式动力学
    Step step("Step-1", Step::Type::ExplicitDynamic);
    step.setTimePeriod(1.0e-3);
    step.addNodeOutputVars({"U", "V", "RF"});
    step.addElementOutputVars({"S", "E"});
    addStep(std::move(step));

    // Assembly 已由 createPart 登记；Part 的节点视图在 finalizeElements -> buildTopology 中生成
    finalizeElements();     // 挂截面 + 建立积分点 + 双向拓扑绑定
    assembleLumpedMass();
}

void FemModle::run() {
    if (steps().empty()) {
        std::cout << "[FemModle] no step defined, nothing to solve\n";
        return;
    }
    for (const auto& step : steps()) {
        auto solver = createSolver(step.type());
        if (!solver) {
            std::cout << "[FemModle] step '" << step.name()
                      << "' has unknown type, skipped\n";
            continue;
        }
        std::cout << "[FemModle] step '" << step.name() << "' -> " << solver->name() << "\n";
        solver->solve(*this);
    }
}

// ---------------- 节点 ----------------
Node* FemModle::addNode(int id, double x, double y, double z) {
    // 与旧行为一致：同 id 的节点只更新坐标，不重复创建
    if (Node* existing = findNode(id)) {
        existing->setCoords(x, y, z);
        return existing;
    }
    nodeStore_.push_back(std::make_unique<Node>(id, x, y, z));
    Node* n = nodeStore_.back().get();
    nodes_.push_back(n);
    return n;
}

Node* FemModle::findNode(int id) {
    for (Node* n : nodes_)
        if (n->getId() == id) return n;
    return nullptr;
}

const Node* FemModle::findNode(int id) const {
    for (const Node* n : nodes_)
        if (n->getId() == id) return n;
    return nullptr;
}

// ---------------- 单元 ----------------
void FemModle::registerElement(Element* elem) {
    // 唯一入口是 Part::addElement（同一单元只会被登记一次），直接追加即可
    if (elem) elementPtrs_.push_back(elem);
}

Element* FemModle::findElement(int id) {
    for (Element* e : elementPtrs_)
        if (e->getId() == id) return e;
    return nullptr;
}

const Element* FemModle::findElement(int id) const {
    for (const Element* e : elementPtrs_)
        if (e->getId() == id) return e;
    return nullptr;
}

// ---------------- Part ----------------
Part& FemModle::createPart(const std::string& name) {
    for (Part* p : parts_)
        if (p->name() == name) return *p;

    partStore_.push_back(std::make_unique<Part>(name));
    Part* p = partStore_.back().get();
    p->setModel(this);              // 回程：Part -> FemModle
    parts_.push_back(p);            // 正向：FemModle -> Part
    assembly_.registerPart(p);      // 总装实例登记（不复制所有权）
    return *p;
}

Part* FemModle::findPart(const std::string& name) {
    for (Part* p : parts_)
        if (p->name() == name) return p;
    return nullptr;
}

Part& FemModle::defaultPart() {
    if (!parts_.empty()) return *parts_.back();
    return createPart("PART-1");
}

void FemModle::elementNodeCoords(const Element& elem, double* out) const {
    const int n = elem.numNodes();
    for (int a = 0; a < n; ++a) {
        const Node* nd = elem.node(a);
        if (!nd)
            throw std::runtime_error("FemModle: element " + std::to_string(elem.getId())
                                     + " has no node pointer at position " + std::to_string(a)
                                     + " (call buildTopology first)");
        out[3 * a + 0] = nd->x();
        out[3 * a + 1] = nd->y();
        out[3 * a + 2] = nd->z();
    }
}

// ---------------- 集合 ----------------
NodeSet& FemModle::createNodeSet(const std::string& name) {
    auto [it, _] = nodeSets_.try_emplace(name, NodeSet(name));
    return it->second;
}

ElementSet& FemModle::createElementSet(const std::string& name) {
    auto [it, _] = elemSets_.try_emplace(name, ElementSet(name));
    return it->second;
}

NodeSet* FemModle::findNodeSet(const std::string& name) {
    auto it = nodeSets_.find(name);
    return it == nodeSets_.end() ? nullptr : &it->second;
}

ElementSet* FemModle::findElementSet(const std::string& name) {
    auto it = elemSets_.find(name);
    return it == elemSets_.end() ? nullptr : &it->second;
}

// ---------------- 材料与截面 ----------------
Material& FemModle::addMaterial(std::unique_ptr<Material> mat) {
    Material& ref = *mat;
    materials_[ref.name()] = std::move(mat);
    return ref;
}

Material* FemModle::findMaterial(const std::string& name) {
    auto it = materials_.find(name);
    return it == materials_.end() ? nullptr : it->second.get();
}

Section& FemModle::addSection(std::unique_ptr<Section> sec) {
    Section& ref = *sec;
    sections_.push_back(std::move(sec));
    return ref;
}

// ---------------- 边界与载荷 ----------------
BoundaryCondition& FemModle::addBoundaryCondition(std::unique_ptr<BoundaryCondition> bc) {
    BoundaryCondition& ref = *bc;
    bcs_.push_back(std::move(bc));
    return ref;
}

Load& FemModle::addLoad(std::unique_ptr<Load> load) {
    Load& ref = *load;
    loads_.push_back(std::move(load));
    return ref;
}

// ---------------- 分析步 ----------------
Step& FemModle::addStep(Step step) {
    steps_.push_back(std::move(step));
    return steps_.back();
}

// ---------------- 拓扑绑定（双向） ----------------
void FemModle::buildTopology() {
    // 先清反向表与归属，保证重复调用幂等
    for (Node* n : nodes_) {
        n->clearElements();
        n->setPart(nullptr);
    }

    // 每个 Part 独立处理自己的单元；Part 的节点视图由单元引用去重得到
    for (Part* part : parts_) {
        for (Element* elem : part->elements()) {
            std::vector<Node*> ptrs;
            ptrs.reserve(elem->nodeIds().size());
            for (int nid : elem->nodeIds()) {
                Node* n = findNode(nid);
                if (!n)
                    throw std::runtime_error("FemModle: element " + std::to_string(elem->getId())
                                             + " references missing node " + std::to_string(nid));
                ptrs.push_back(n);
            }
            elem->setNodePointers(std::move(ptrs));       // 正向：Element -> Node
            for (Node* n : elem->nodes()) n->addElement(elem);   // 反向：Node -> Element
        }
        part->bindNodes();                                // Part -> Node（去重）+ Node::part()
    }
}

// ---------------- 装配 ----------------
void FemModle::finalizeElements() {
    buildTopology();

    // 为每个单元挂接截面（按 elset 匹配）并建立积分点及其材料状态
    for (Element* elem : elementPtrs_) {
        for (auto& secPtr : sections_) {
            auto* solid = dynamic_cast<SolidSection*>(secPtr.get());
            if (!solid) continue;
            ElementSet* es = findElementSet(solid->elsetName());
            if (es && es->contains(elem->getId())) {
                elem->setSection(solid);
                Material* mat = findMaterial(solid->materialName());
                if (mat) elem->initializeIntegrationPoints(*mat);
                break;
            }
        }
    }
}

void FemModle::assembleLumpedMass() {
    for (Node* n : nodes_) n->resetMass();

    for (Element* elem : elementPtrs_) {
        auto* solid = dynamic_cast<const SolidSection*>(elem->section());
        if (!solid) continue;
        Material* mat = findMaterial(solid->materialName());
        if (!mat) continue;
        const double rho = mat->density();
        const double t = solid->thickness();
        if (rho <= 0.0) continue;

        const int n = elem->numNodes();
        // 复用缓冲：整次装配只在首次调用时分配内存
        coordScratch_.resize(static_cast<size_t>(3 * n));
        massScratch_.resize(static_cast<size_t>(n));
        elementNodeCoords(*elem, coordScratch_.data());
        elem->lumpedMass(rho, t, coordScratch_.data(), massScratch_.data());

        for (int a = 0; a < n; ++a) {
            if (Node* nd = elem->node(a))
                nd->addMass(massScratch_[static_cast<size_t>(a)]);
        }
    }
}

// ---------------- 摘要 ----------------
void FemModle::summary(std::ostream& os) const {
    os << "========== FEM Model Summary: " << name_ << " ==========\n";
    os << "[Nodes]      " << nodes_.size() << "\n";
    os << "[Elements]   " << elementPtrs_.size();
    int nQ4 = 0;
    for (const Element* e : elementPtrs_) if (dynamic_cast<const Q4*>(e)) ++nQ4;
    os << "  (Q4: " << nQ4 << ")\n";

    // 维度类型统计：1D / 2D / 3D
    {
        int dimCount[4] = {0, 0, 0, 0};
        for (const Element* e : elementPtrs_) {
            const int d = e->dimension();
            if (d >= 1 && d <= 3) ++dimCount[d];
        }
        os << "   dimension types:";
        for (int d = 1; d <= 3; ++d)
            os << "  " << d << "D=" << dimCount[d];
        os << "\n";
        // 单元数量较少时逐个列出，保证每个单元都有明确的维度标识
        if (elementPtrs_.size() <= 32) {
            for (const Element* e : elementPtrs_)
                os << "   - elem " << e->getId() << " [" << e->type() << "] "
                   << e->dimensionLabel() << "\n";
        }
    }

    // 拓扑关系概览：验证双向绑定确实建立
    {
        size_t links = 0, orphanNodes = 0, unbound = 0;
        for (const Node* n : nodes_) {
            links += n->elements().size();
            if (n->elements().empty()) ++orphanNodes;
        }
        for (const Element* e : elementPtrs_) if (!e->topologyBound()) ++unbound;
        size_t elemsInParts = 0;
        for (const Part* p : parts_) elemsInParts += p->elements().size();
        os << "[Topology]   node->element links: " << links
           << ", nodes w/o element: " << orphanNodes
           << ", unbound elements: " << unbound << "\n";
        os << "             parts: " << parts_.size()
           << ", elements in parts: " << elemsInParts
           << " / index: " << elementPtrs_.size()
           << ", nodes: " << nodes_.size() << "\n";
    }

    os << "[NodeSets]   " << nodeSets_.size() << "\n";
    for (auto& kv : nodeSets_)
        os << "   - " << kv.first << " (" << kv.second.size() << " nodes)\n";
    os << "[ElemSets]   " << elemSets_.size() << "\n";
    for (auto& kv : elemSets_)
        os << "   - " << kv.first << " (" << kv.second.size() << " elems)\n";

    os << "[Materials]  " << materials_.size() << "\n";
    for (auto& kv : materials_) {
        const Material* m = kv.second.get();
        os << "   - " << m->name() << " : " << m->kind()
           << ", density = " << m->density() << "\n";
        if (auto* em = dynamic_cast<const ElasticMaterial*>(m))
            os << "     E = " << em->young() << ", nu = " << em->poisson() << "\n";
    }

    os << "[Sections]   " << sections_.size() << "\n";
    for (auto& s : sections_) {
        os << "   - " << s->kind();
        if (auto* ss = dynamic_cast<const SolidSection*>(s.get()))
            os << " : elset=" << ss->elsetName() << ", material=" << ss->materialName()
               << ", thickness=" << ss->thickness();
        os << "\n";
    }

    os << "[BCs]        " << bcs_.size() << "\n";
    for (auto& bc : bcs_)
        os << "   - " << bc->kind() << " on '" << bc->target()
           << "' dof " << bc->firstDof() << "-" << bc->lastDof()
           << " = " << bc->value() << "\n";

    os << "[Loads]      " << loads_.size() << "\n";
    for (auto& ld : loads_) {
        os << "   - " << ld->kind() << " on '" << ld->target() << "'";
        if (auto* cl = dynamic_cast<const ConcentratedLoad*>(ld.get()))
            os << " dof " << cl->dof() << " = " << cl->magnitude();
        if (auto* dl = dynamic_cast<const DistributedLoad*>(ld.get()))
            os << " label " << dl->label() << " = " << dl->magnitude();
        os << "\n";
    }

    os << "[Parts]      " << parts_.size() << "\n";
    for (const Part* p : parts_) {
        os << "   - " << p->name() << " (" << p->nodes().size() << " nodes, "
           << p->elements().size() << " elems";
        if (p->model() == this) os << ", owner ok";
        os << ")\n";
    }

    os << "[Steps]      " << steps_.size() << "\n";
    for (auto& st : steps_) {
        os << "   - '" << st.name() << "' type=" << st.typeName();
        if (st.type() == Step::Type::ExplicitDynamic)
            os << ", period=" << st.timePeriod();
        os << ", nodeOut=[";
        for (size_t i = 0; i < st.nodeOutputVars().size(); ++i)
            os << (i ? "," : "") << st.nodeOutputVars()[i];
        os << "], elemOut=[";
        for (size_t i = 0; i < st.elementOutputVars().size(); ++i)
            os << (i ? "," : "") << st.elementOutputVars()[i];
        os << "]\n";
    }

    // 质量统计：节点数值已内联在 Node 内
    double totalMass = 0.0;
    size_t withMass = 0;
    for (const Node* n : nodes_) {
        if (n->mass() > 0.0) { ++withMass; totalMass += n->mass(); }
    }
    os << "[Mass]       nodes with mass: " << withMass
       << ", total lumped mass = " << std::scientific << totalMass << std::defaultfloat << "\n";
    os << "================================================\n";
}

} // namespace DGFEM
