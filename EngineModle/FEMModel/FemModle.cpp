#include "FemModle.h"

#include "Boundary/BoundaryCondition.h"
#include "Boundary/Load.h"
#include "../../Core/Section.h"
#include "section/SolidSection.h"
#include "section/ShellSection.h"
#include "section/BeamSection.h"
#include "Materials/MaterialType/ElasticMaterial.h"
#include "Element/Solid/2D/Q4.h"
#include "../../Reader/Abaqus_Reader.h"
#include "../../Solvers/Solvers.h"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <map>
#include <memory>
#include <stdexcept>
#include <tuple>

namespace DGFEM {

FemModle::FemModle() : assemblyStore_(std::make_unique<Assembly>()), assembly_(assemblyStore_.get()), output_("out/vtk") {}
FemModle::FemModle(std::string name) : name_(std::move(name)), assemblyStore_(std::make_unique<Assembly>()), assembly_(assemblyStore_.get()), output_("out/vtk") {}

// ---------------- 流程 ----------------
bool FemModle::loadFromInp(const std::string& path) {
    Abaqus_Reader reader;
    if (!reader.read(path, *this)) return false;
    if (!reader.unknownKeywords().empty())
        std::cout << "[FemModle] " << reader.unknownKeywords().size()
                  << " unsupported keyword block(s) kept (see warnings)\n";
    if (name_.empty()) {
        const std::string stem = std::filesystem::path(path).stem().string();
        if (!stem.empty()) setName(stem);
    }
    return true;
}

void FemModle::buildDemoPlate(int nx, int ny, double lx, double ly) {
    setName("DemoPlate");
    auto nid = [nx](int i, int j) { return j * (nx + 1) + i + 1; };
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i)
            addNode(nid(i, j), lx * i / nx, ly * j / ny);

    Part& part = createPart("PART-PLATE");
    int eid = 1;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            part.addElement(std::make_unique<Q4>(
                eid++, std::vector<int>{nid(i, j), nid(i + 1, j),
                                        nid(i + 1, j + 1), nid(i, j + 1)}));

    auto& all = createElementSet("ALL");
    for (int e = 1; e < eid; ++e) all.add(e);
    auto& left = createNodeSet("LEFT");
    auto& right = createNodeSet("RIGHT");
    for (int j = 0; j <= ny; ++j) { left.add(nid(0, j)); right.add(nid(nx, j)); }

    auto mat = std::make_unique<ElasticMaterial>("STEEL", 2.1e11, 0.3);
    mat->setDensity(7800.0);
    addMaterial(std::move(mat));
    addSection(std::make_unique<SolidSection>("ALL", "STEEL", 0.01));

    addBoundaryCondition(std::make_unique<DisplacementBC>("LEFT", 1, 2, 0.0));
    addLoad(std::make_unique<ConcentratedLoad>("RIGHT", 1, 1.0e6));

    Step step("Step-1", Step::Type::ExplicitDynamic);
    step.setTimePeriod(1.0e-3);
    step.addNodeOutputVars({"U", "V", "RF"});
    step.addElementOutputVars({"S", "E"});
    addStep(std::move(step));

    finalizeElements();
    assembleLumpedMass();
}

void FemModle::run() {
    if (steps_.empty()) {
        std::cout << "[FemModle] no step defined, nothing to solve\n";
        return;
    }
    for (Step* step : steps_) {
        // 求解器对象挂到 Step 内（任务要求）；工厂按步类型选择派生类
        if (!step->solver())
            step->setSolver(createSolver(step->type()));
        Solver* solver = step->solver();
        if (!solver) {
            std::cout << "[FemModle] step '" << step->name() << "' has unknown type, skipped\n";
            continue;
        }
        // TimeControl <-> Step 关联：本步时长注入时间控制器并复位推进
        step->setTimeControl(&timeControl_);
        timeControl_.setTotalTime(step->timePeriod());
        timeControl_.setDt(0.0);

        std::cout << "[FemModle] step '" << step->name() << "' -> " << solver->name() << "\n";
        solver->solve(*this, *step);
    }
}

// ---------------- Amplitude（*AMPLITUDE 幅值曲线注册表）----------------
Amplitude* FemModle::addAmplitude(std::unique_ptr<Amplitude> amp) {
    if (!amp) return nullptr;
    Amplitude* raw = amp.get();
    amplitudeStore_.push_back(std::move(amp));
    amplitudeByName_[raw->name()] = raw;
    return raw;
}

Amplitude* FemModle::findAmplitude(const std::string& name) {
    const auto it = amplitudeByName_.find(name);
    return it != amplitudeByName_.end() ? it->second : nullptr;
}

// ---------------- 节点 ----------------
Node* FemModle::addNode(int id, double x, double y, double z) {
    if (Node* existing = findNode(id)) {
        existing->setCoords(x, y, z);
        return existing;
    }
    nodeStore_.push_back(std::make_unique<Node>(id, x, y, z));
    Node* n = nodeStore_.back().get();
    // 局部ID = 压缩连续编号（即节点在 nodes_ 中的序号），仅存于模型级映射，
    // 节点对象本身只保存 局部自由度->整体自由度 映射（globalDofs_）
    const int localId = static_cast<int>(nodes_.size());
    // 局部自由度 -> 整体自由度 映射（组装专用）：
    // 整体自由度 = 局部ID * kMaxDof + 局部自由度分量
    n->assignGlobalDofs(localId * Node::kMaxDof);
    nodes_.push_back(n);
    localToGlobalId_.push_back(id);
    globalToLocalId_[id] = localId;
    return n;
}

Node* FemModle::findNode(int id) {
    const auto it = globalToLocalId_.find(id);
    return it != globalToLocalId_.end() ? nodes_[static_cast<size_t>(it->second)] : nullptr;
}
const Node* FemModle::findNode(int id) const {
    const auto it = globalToLocalId_.find(id);
    return it != globalToLocalId_.end() ? nodes_[static_cast<size_t>(it->second)] : nullptr;
}

int FemModle::globalIdOf(int localId) const {
    return (localId >= 0 && localId < static_cast<int>(localToGlobalId_.size()))
               ? localToGlobalId_[static_cast<size_t>(localId)] : -1;
}

int FemModle::localIdOf(int globalId) const {
    const auto it = globalToLocalId_.find(globalId);
    return it != globalToLocalId_.end() ? it->second : -1;
}

// ---------------- 单元 ----------------
void FemModle::registerElement(Element* elem) {
    if (elem) elementPtrs_.push_back(elem);
}
Element* FemModle::findElement(int id) {
    for (Element* e : elementPtrs_) if (e->getId() == id) return e;
    return nullptr;
}
const Element* FemModle::findElement(int id) const {
    for (const Element* e : elementPtrs_) if (e->getId() == id) return e;
    return nullptr;
}

// ---------------- Part ----------------
Part& FemModle::createPart(const std::string& name) {
    for (Part* p : parts_) if (p->name() == name) return *p;
    partStore_.push_back(std::make_unique<Part>(name));
    Part* p = partStore_.back().get();
    p->setModel(this);
    parts_.push_back(p);
    assembly_->registerPart(p);
    return *p;
}
Part* FemModle::findPart(const std::string& name) {
    for (Part* p : parts_) if (p->name() == name) return p;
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
                                     + " has no node pointer at position " + std::to_string(a));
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

// ---------------- 材料 / 截面 ----------------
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

// ---------------- 边界 / 载荷 ----------------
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
    stepStore_.push_back(std::make_unique<Step>(std::move(step)));
    Step* ptr = stepStore_.back().get();
    steps_.push_back(ptr);
    return *ptr;
}

// ---------------- 拓扑绑定 ----------------
void FemModle::buildTopology() {
    for (Node* n : nodes_) { n->clearElements(); n->setPart(nullptr); }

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
            elem->setNodePointers(std::move(ptrs));
            for (Node* n : elem->nodes()) n->addElement(elem);
        }
        part->bindNodes();
    }
}

void FemModle::finalizeElements() {
    buildTopology();
    // 组装日志：单元-节点拓扑已绑定（指针 + 反向邻接）
    std::cout << "[Assembly] topology bound: " << elementPtrs_.size() << " elements\n";

    int nResolved = 0;
    for (Element* elem : elementPtrs_) {
        for (auto& secPtr : sections_) {
            // 泛化接口：经 Section 基类虚函数取 elset/厚度，材料以指针解析
            if (!secPtr) continue;
            const std::string& elset = secPtr->elsetName();
            ElementSet* es = findElementSet(elset);
            if (es && es->contains(elem->getId())) {
                elem->setSection(secPtr.get());
                // 截面 -> 材料指针解析（只做一次；名字来自 *SECTION, MATERIAL=）
                if (!secPtr->material()) {
                    Material* mat = findMaterial(secPtr->materialName());
                    secPtr->setMaterial(mat);
                }
                if (Material* mat = secPtr->material())
                    elem->initializeIntegrationPoints(*mat);
                ++nResolved;
                break;
            }
        }
    }
    // 组装日志：截面/材料/积分点解析完成的单元数
    std::cout << "[Assembly] sections resolved: " << nResolved << "/"
              << elementPtrs_.size() << " elements\n";
}

void FemModle::assembleLumpedMass() {
    for (Node* n : nodes_) n->resetMass();
    for (Element* elem : elementPtrs_) {
        const Section* sec = elem->section();
        if (!sec) continue;
        const Material* matC = sec->material();
        if (!matC) {
            // 兜底：截面材料指针未解析（如直接调用本函数）则在此解析
            Material* m = findMaterial(sec->materialName());
            if (m) { const_cast<Section*>(sec)->setMaterial(m); matC = m; }
        }
        if (!matC || matC->density() <= 0.0) continue;

        const int n = elem->numNodes();
        coordScratch_.resize(static_cast<size_t>(3 * n));
        massScratch_.resize(static_cast<size_t>(n));
        elementNodeCoords(*elem, coordScratch_.data());
        elem->lumpedMass(matC->density(), sec->thickness(), coordScratch_.data(),
                         massScratch_.data());
        for (int a = 0; a < n; ++a)
            if (Node* nd = elem->node(a)) nd->addMass(massScratch_[static_cast<size_t>(a)]);
    }

    // 组装日志：集中质量已装配到节点（与 summary 中 [Mass] 一致）
    int nWithMass = 0;
    double totalMass = 0.0;
    for (const Node* nd : nodes_) {
        if (nd->mass() > 0.0) { ++nWithMass; totalMass += nd->mass(); }
    }
    std::cout << "[Assembly] lumped mass: " << nWithMass << " nodes, total = "
              << totalMass << "\n";
}

// ---------------- 摘要 ----------------
void FemModle::summary(std::ostream& os) const {
    os << "========== FEM Model Summary: " << name_ << " ==========\n";
    os << "[Nodes]      " << nodes_.size() << "\n";
    os << "[Elements]   " << elementPtrs_.size() << "  (by type: ";
    {
        std::map<std::string, int> byType;
        for (const Element* e : elementPtrs_) ++byType[e->type()];
        bool first = true;
        for (auto& kv : byType) {
            if (!first) os << ", ";
            os << kv.first << "=" << kv.second;
            first = false;
        }
    }
    os << ")\n";
    {
        int dimCount[4] = {0, 0, 0, 0};
        int catCount[6] = {0, 0, 0, 0, 0, 0};
        for (const Element* e : elementPtrs_) {
            const int d = e->dimension();
            if (d >= 1 && d <= 3) ++dimCount[d];
            ++catCount[static_cast<int>(e->category())];
        }
        os << "   dimension types:";
        for (int d = 1; d <= 3; ++d) os << "  " << d << "D=" << dimCount[d];
        os << "\n   categories: Solid=" << catCount[static_cast<int>(Element::Category::Solid)]
           << " Shell=" << catCount[static_cast<int>(Element::Category::Shell)]
           << " Beam=" << catCount[static_cast<int>(Element::Category::Beam)]
           << " Structural=" << catCount[static_cast<int>(Element::Category::Structural)]
           << " Cohesive=" << catCount[static_cast<int>(Element::Category::Cohesive)]
           << " Unknown=" << catCount[static_cast<int>(Element::Category::Unknown)] << "\n";
        // 积分方案：按 (类型, 每单元高斯点数, 是否缩减积分) 汇总，验证 S4R 确为 1 点缩减积分
        {
            std::map<std::tuple<std::string, int, bool>, int> byScheme;
            for (const Element* e : elementPtrs_)
                ++byScheme[std::make_tuple(e->type(), e->numIntegrationPoints(),
                                           e->reducedIntegration())];
            os << "   integration schemes (type / gauss-pts / reduced):\n";
            for (auto& kv : byScheme)
                os << "     - " << std::get<0>(kv.first)
                   << ": " << std::get<1>(kv.first) << " gpt"
                   << (std::get<2>(kv.first) ? " [REDUCED]" : " [full]")
                   << "  x" << kv.second << "\n";
        }
        if (elementPtrs_.size() <= 32)
            for (const Element* e : elementPtrs_)
                os << "   - elem " << e->getId() << " [" << e->type() << "] " << e->dimensionLabel() << "\n";
    }
    {
        size_t links = 0, orphanNodes = 0, unbound = 0;
        for (const Node* n : nodes_) { links += n->elements().size(); if (n->elements().empty()) ++orphanNodes; }
        for (const Element* e : elementPtrs_) if (!e->topologyBound()) ++unbound;
        os << "[Topology]   node->element links: " << links
           << ", nodes w/o element: " << orphanNodes << ", unbound elements: " << unbound << "\n";
        os << "             parts: " << parts_.size()
           << ", nodes: " << nodes_.size() << ", elements: " << elementPtrs_.size() << "\n";
    }
    os << "[NodeSets]   " << nodeSets_.size() << "\n";
    for (auto& kv : nodeSets_) os << "   - " << kv.first << " (" << kv.second.size() << " nodes)\n";
    os << "[ElemSets]   " << elemSets_.size() << "\n";
    for (auto& kv : elemSets_) os << "   - " << kv.first << " (" << kv.second.size() << " elems)\n";
    os << "[Materials]  " << materials_.size() << "\n";
    for (auto& kv : materials_) {
        const Material* m = kv.second.get();
        os << "   - " << m->name() << " : " << m->kind() << ", density = " << m->density() << "\n";
        if (auto* em = dynamic_cast<const ElasticMaterial*>(m))
            os << "     E = " << em->young() << ", nu = " << em->poisson() << "\n";
    }
    os << "[Sections]   " << sections_.size() << "\n";
    for (auto& s : sections_) os << "   - " << s->kind() << "\n";
    os << "[BCs]        " << bcs_.size() << "\n";
    for (auto& bc : bcs_)
        os << "   - " << bc->kind() << " on '" << bc->target() << "' dof "
           << bc->firstDof() << "-" << bc->lastDof() << " = " << bc->value() << "\n";
    os << "[Loads]      " << loads_.size() << "\n";
    for (auto& ld : loads_) os << "   - " << ld->kind() << " on '" << ld->target() << "'\n";
    os << "[Parts]      " << parts_.size() << "\n";
    for (const Part* p : parts_)
        os << "   - " << p->name() << " (" << p->nodes().size() << " nodes, "
           << p->elements().size() << " elems" << (p->model() == this ? ", owner ok" : "") << ")\n";
    os << "[Assembly]   " << (assembly().name().empty() ? "(unnamed)" : assembly().name())
       << ", " << assembly().instances().size() << " instance(s)\n";
    for (const auto& [iname, ipart] : assembly().instances())
        os << "   - " << iname << " -> part '"
           << (ipart ? ipart->name() : std::string("?")) << "'\n";
    os << "[Amplitudes] " << amplitudeStore_.size() << "\n";
    for (const auto& a : amplitudeStore_)
        os << "   - " << a->name() << " (" << a->definition() << ")\n";
    os << "[Steps]      " << steps_.size() << "\n";
    for (const Step* st : steps_) {
        os << "   - '" << st->name() << "' type=" << st->typeName();
        if (st->type() == Step::Type::ExplicitDynamic) os << ", period=" << st->timePeriod();
        os << ", nlgeom=" << (st->nlgeom() ? "YES" : "NO") << "\n";
    }
    double totalMass = 0.0; size_t withMass = 0;
    for (const Node* n : nodes_) if (n->mass() > 0.0) { ++withMass; totalMass += n->mass(); }
    os << "[Mass]       nodes with mass: " << withMass
       << ", total lumped mass = " << std::scientific << totalMass << std::defaultfloat << "\n";
    os << "================================================\n";
}

} // namespace DGFEM




