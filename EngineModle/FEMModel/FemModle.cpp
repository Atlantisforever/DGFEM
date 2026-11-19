#include "FemModle.h"

#include "Boundary/BoundaryCondition.h"
#include "Boundary/Load.h"
#include "../../Core/Section.h"
#include "section/SolidSection.h"
#include "section/ShellSection.h"
#include "section/BeamSection.h"
#include "Materials/MaterialType/ElasticMaterial.h"
#include "Materials/MaterialType/FluidMaterial.h"
#include "../../Core/BulkViscosity.h"
#include "Element/Continuum/Solid/2D/CPS4.h"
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
            part.addElement(std::make_unique<CPS4>(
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
    if (it == globalToLocalId_.end() || it->second < 0 ||
        it->second >= static_cast<int>(nodes_.size())) return nullptr;
    return nodes_[static_cast<size_t>(it->second)];
}

int FemModle::allocateNodeId() {
    // 跳过任何已占用的编号，保证新编号在模型内唯一。
    while (findNode(nextNodeId_)) ++nextNodeId_;
    return nextNodeId_++;
}
const Node* FemModle::findNode(int id) const {
    const auto it = globalToLocalId_.find(id);
    if (it == globalToLocalId_.end() || it->second < 0 ||
        it->second >= static_cast<int>(nodes_.size())) return nullptr;
    return nodes_[static_cast<size_t>(it->second)];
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
    for (Element* e : elementPtrs_) if (e && e->getId() == id) return e;
    return nullptr;
}
const Element* FemModle::findElement(int id) const {
    for (const Element* e : elementPtrs_) if (e && e->getId() == id) return e;
    return nullptr;
}

// ---------------- Part ----------------
Part& FemModle::createPart(const std::string& name) {
    for (Part* p : parts_) if (p && p->name() == name) return *p;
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

// ---------------- 集合 ----------------
NodeSet& FemModle::createNodeSet(const std::string& name) {
    auto [it, _] = nodeSets_.try_emplace(name, NodeSet(name));
    it->second.setOwner(this, Set::Scope::Model, name_);
    return it->second;
}
ElementSet& FemModle::createElementSet(const std::string& name) {
    auto [it, _] = elemSets_.try_emplace(name, ElementSet(name));
    it->second.setOwner(this, Set::Scope::Model, name_);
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

void FemModle::addDataBlock(std::unique_ptr<AbaqusDataBlock> block) {
    if (block) dataBlocks_.push_back(std::move(block));
}

void FemModle::addOutputFilter(std::unique_ptr<OutputFilter> filter) {
    if (filter) outputFilters_.push_back(std::move(filter));
}

void FemModle::addMassScaling(std::unique_ptr<MassScaling> scaling) {
    if (scaling) massScalings_.push_back(std::move(scaling));
}

void FemModle::addInteraction(std::unique_ptr<InteractionObject> interaction) {
    if (interaction) interactions_.push_back(std::move(interaction));
}

Orientation& FemModle::addOrientation(std::unique_ptr<Orientation> orientation) {
    Orientation& ref = *orientation;
    orientationByName_[ref.name()] = &ref;
    orientations_.push_back(std::move(orientation));
    return ref;
}

Orientation* FemModle::findOrientation(const std::string& name) {
    auto it = orientationByName_.find(name);
    return it == orientationByName_.end() ? nullptr : it->second;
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
    for (Node* n : nodes_) {
        if (!n) continue;
        n->clearElements();
        n->setPart(nullptr);
    }

    for (Part* part : parts_) {
        if (!part) continue;
        for (Element* elem : part->elements()) {
            if (!elem) continue;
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
            for (Node* n : elem->nodes()) {
                if (n) n->addElement(elem);
            }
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

// ---------------- 摘要 ----------------
void FemModle::summary(std::ostream& os) const {
    os << "========== FEM Model Summary: " << name_ << " ==========\n";
    os << "[Nodes]      " << nodes_.size() << "\n";
    std::size_t assemblyNodeCount = 0;
    for (const Node* n : nodes_) if (n && n->part() == nullptr) ++assemblyNodeCount;
    os << "[Assembly Nodes] " << assemblyNodeCount;
    os << "\n";
    for (const Node* n : nodes_) {
        if (!n || n->part() != nullptr) continue;
        os << "   - node " << n->getId() << "  ("
           << n->x() << ", " << n->y() << ", " << n->z() << ")";
        std::vector<std::string> memberships;
        for (const auto& kv : nodeSets_) {
            if (kv.second.contains(n->getId())) memberships.push_back(kv.first);
        }
        if (!memberships.empty()) {
            os << "  node sets:";
            for (const auto& name : memberships) os << " " << name;
        }
        os << "\n";
    }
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
        std::vector<int> catCount(Element::categoryCount(), 0);
        for (const Element* e : elementPtrs_) {
            const int d = e->dimension();
            if (d >= 1 && d <= 3) ++dimCount[d];
            const auto category = static_cast<std::size_t>(e->category());
            if (category < catCount.size()) ++catCount[category];
        }
        os << "   dimension types:";
        for (int d = 1; d <= 3; ++d) os << "  " << d << "D=" << dimCount[d];
        os << "\n   categories:\n";
        const auto structural = static_cast<std::size_t>(Element::Category::Structural);
        const auto shell = static_cast<std::size_t>(Element::Category::Shell);
        const auto beam = static_cast<std::size_t>(Element::Category::Beam);
        const auto cohesive = static_cast<std::size_t>(Element::Category::Cohesive);
        const auto gasket = static_cast<std::size_t>(Element::Category::Gasket);
        std::size_t rodCount = 0;
        for (const Element* element : elementPtrs_) {
            if (element && !element->type().empty() && element->type()[0] == 'T') ++rodCount;
        }
        os << "     - Structural: " << (catCount[structural] + catCount[shell] + catCount[beam]) << "\n"
           << "         - Shell: " << catCount[shell] << "\n"
           << "         - Beam: " << catCount[beam] << "\n"
           << "         - Rod/Truss: " << rodCount << "\n";
        os << "     - Special Purpose: " << (catCount[cohesive] + catCount[gasket]) << "\n"
           << "         - Cohesive: " << catCount[cohesive] << "\n"
           << "         - Gasket: " << catCount[gasket] << "\n";
        for (std::size_t i = 0; i < Element::categoryCount(); ++i) {
            const auto category = static_cast<Element::Category>(i);
            if (category == Element::Category::Structural ||
                category == Element::Category::Shell ||
                category == Element::Category::Beam ||
                category == Element::Category::Cohesive ||
                category == Element::Category::Gasket)
                continue;
            os << "     - " << Element::categoryName(category)
               << ": " << catCount[i] << "\n";
        }
        os << "\n";
        // 积分方案通过 Element 基类的统一描述汇总。numGaussPoints()
        // 是单元声明的方案点数，适用于尚未绑定材料的模型以及所有派生类。
        {
            std::map<std::tuple<std::string, int, bool>, int> byScheme;
            for (const Element* e : elementPtrs_)
                ++byScheme[std::make_tuple(e->type(), e->numGaussPoints(),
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
                os << "   - elem " << e->getId() << " [" << e->type() << "] "
                   << e->dimensionLabel() << " geometry=" << e->geometryShapeName() << "\n";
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
        if (auto* fm = dynamic_cast<const FluidMaterial*>(m)) {
            os << "     EOS = " << fm->equationOfStateType()
               << " (" << fm->equationOfStateValues().size() << " values)\n";
            os << "     viscosity = " << fm->viscosityDefinition()
               << " (" << fm->viscosityValues().size() << " values)\n";
        }
    }
    os << "[Sections]   " << sections_.size() << "\n";
    for (auto& s : sections_) {
        os << "   - " << s->kind() << "  elset='" << s->elsetName() << "'";
        if (!s->materialName().empty()) os << "  material=" << s->materialName();
        os << "\n";
    }
    os << "[Data Blocks] " << dataBlocks_.size() << "\n";
    for (const auto& block : dataBlocks_)
        if (block) os << "   - *" << block->kind() << " ("
                     << block->data().size() << " data lines)\n";
    os << "[Filters] " << outputFilters_.size() << "\n";
    for (const auto& filter : outputFilters_)
        if (filter) os << "   - " << filter->name() << " ["
                       << filter->type() << "] " << filter->summary() << "\n";
    os << "[Mass Scaling] " << massScalings_.size() << "\n";
    for (const auto& scaling : massScalings_)
        if (scaling) os << "   - FIXED MASS SCALING  " << scaling->summary() << "\n";
    os << "[Interactions] " << interactions_.size() << "\n";
    for (const auto& interaction : interactions_)
        if (interaction) os << "   - " << interaction->keyword()
                           << "  [" << interaction->category() << "]  "
                           << interaction->summary()
                           << (interaction->stepIndex() >= 0 ? " (step data)" : " (model data)") << "\n";
    os << "[BCs]        " << bcs_.size() << "\n";
    for (auto& bc : bcs_)
        os << "   - " << bc->kind() << " on '" << bc->target() << "' dof "
           << bc->firstDof() << "-" << bc->lastDof() << " = " << bc->value() << "\n";
    os << "[Loads]      " << loads_.size() << "\n";
    for (auto& ld : loads_) os << "   - " << ld->kind() << " on '" << ld->target() << "'\n";
    os << "[Parts]      " << parts_.size() << "\n";
    for (const Part* p : parts_) {
        if (!p) continue;
        os << "   - " << p->name() << " (" << p->nodes().size() << " nodes, "
           << p->elements().size() << " elems"
           << (p->model() == this ? ", owner ok" : "") << ")\n";

        // Part 内容概览，便于确认读取状态和定位缺失的 Abaqus 块。
        if (!p->nodes().empty()) {
            int minNode = p->nodes().front()->getId();
            int maxNode = minNode;
            for (const Node* n : p->nodes()) {
                if (!n) continue;
                minNode = std::min(minNode, n->getId());
                maxNode = std::max(maxNode, n->getId());
            }
            os << "       node id range: " << minNode << ".." << maxNode << "\n";
        } else {
            os << "       node id range: (none)\n";
        }

        // 零件内的单元类型构成
        std::map<std::string, int> byType;
        for (const Element* e : p->elements())
            if (e) ++byType[e->type()];
        os << "       element types:";
        if (byType.empty()) os << " (none)";
        for (const auto& kv : byType) os << "  " << kv.first << "=" << kv.second;
        os << "\n";

        std::map<int, int> byDimension;
        std::size_t sectionBound = 0;
        for (const Element* e : p->elements()) {
            if (!e) continue;
            ++byDimension[e->dimension()];
            if (e->section()) ++sectionBound;
        }
        os << "       dimensions:";
        if (byDimension.empty()) os << " (none)";
        for (const auto& kv : byDimension) os << "  " << kv.first << "D=" << kv.second;
        os << "\n";
        os << "       elements with section: " << sectionBound << "/"
           << p->elements().size() << "\n";

        // 截面：Abaqus 允许 *SECTION 家族写在 *PART 内部，读取时挂到该零件
        os << "       sections: " << p->sections().size();
        if (p->sections().empty()) os << "  (none)";
        os << "\n";
        for (const Section* sec : p->sections()) {
            if (!sec) continue;
            os << "         - " << sec->kind() << "  elset='" << sec->elsetName() << "'";
            if (!sec->materialName().empty()) os << "  material=" << sec->materialName();
            os << "\n";
        }

        // 集合名（Abaqus 的集合名是零件局部的，这里按零件分开展示）
        os << "       node sets (" << p->nodeSetNames().size() << "):";
        if (p->nodeSetNames().empty()) os << "  (none)";
        for (const auto& setName : p->nodeSetNames()) os << "  " << setName;
        os << "\n";
        os << "       element sets (" << p->elementSetNames().size() << "):";
        if (p->elementSetNames().empty()) os << "  (none)";
        for (const auto& setName : p->elementSetNames()) os << "  " << setName;
        os << "\n";
    }
    os << "[Assembly]   " << (assembly().name().empty() ? "(unnamed)" : assembly().name())
       << ", " << assembly().instances().size() << " instance(s)\n";
    for (const Instance* inst : assembly().instances()) {
        if (!inst) continue;
        os << "   - " << inst->name() << " -> part '"
           << (inst->part() ? inst->part()->name() : std::string("(embedded)"))
           << "'\n";
        if (inst->hasTranslation()) {
            const auto& t = inst->translation();
            os << "       translation: (" << t[0] << ", " << t[1]
               << ", " << t[2] << ")\n";
        }
        if (inst->hasRotation()) {
            const auto& point = inst->rotationPoint();
            const auto& axis = inst->rotationAxis();
            os << "       rotation: " << inst->rotationAngle()
               << " deg @ (" << point[0] << ", " << point[1]
               << ", " << point[2] << ")\n"
               << "       axis: (" << axis[0] << ", " << axis[1]
               << ", " << axis[2] << ")\n";
        }
        if (!inst->hasTranslation() && !inst->hasRotation())
            os << "       placement: identity\n";
    }
    os << "[Amplitudes] " << amplitudeStore_.size() << "\n";
    for (const auto& a : amplitudeStore_)
        os << "   - " << a->name() << " (" << a->definition() << ")\n";
    os << "[Steps]      " << steps_.size() << "\n";
    for (const Step* st : steps_) {
        os << "   - '" << st->name() << "'\n";
        os << "       type: " << st->typeName() << "\n";
        if (st->type() == Step::Type::ExplicitDynamic)
            os << "       period: " << st->timePeriod() << "\n";
        os << "       nlgeom: " << (st->nlgeom() ? "YES" : "NO") << "\n"
           << "       boundary conditions: " << st->boundaryConditions().size() << "\n"
           << "       loads: " << st->loads().size() << "\n"
           << "       mass scaling: " << st->massScalings().size() << "\n";
        for (const auto& bc : st->boundaryConditions())
            os << "       bc:  " << bc->kind() << " on '" << bc->target() << "' dof "
               << bc->firstDof() << "-" << bc->lastDof() << " = " << bc->value() << "\n";
        for (const auto& ld : st->loads())
            os << "       ld:  " << ld->kind() << " on '" << ld->target() << "'\n";
        if (st->bulkViscosity())
            os << "       bulk viscosity: linear=" << st->bulkViscosity()->linear()
               << ", quadratic=" << st->bulkViscosity()->quadratic() << "\n";
    }
    os << "================================================\n";
}

} // namespace DGFEM


