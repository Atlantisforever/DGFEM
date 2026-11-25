#include "FemModle.h"

#include "Boundary/BoundaryCondition.h"
#include "Boundary/Load.h"
#include "../../Core/Section.h"
#include "section/SolidSection.h"
#include "section/ShellSection.h"
#include "section/BeamSection.h"
#include "Element/Structural/Shell/ShellElement.h"
#include "Materials/MaterialType/ElasticMaterial.h"
#include "Materials/MaterialType/FluidMaterial.h"
#include "../../Core/BulkViscosity.h"
#include "Element/Continuum/Solid/2D/CPS4.h"
#include "../../Reader/Abaqus_Reader.h"

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <map>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

namespace DGFEM {
namespace {

void initializeElementState(Element& element) {
    const auto* section = element.section();
    if (!section || !section->material() || !element.topologyBound()) {
        element.clearIntegrationPoints();
        return;
    }
    try {
        element.initializeIntegrationPoints(*section->material());
        if (!element.integrationPointsValid())
            throw std::runtime_error("invalid material-point ownership");
    } catch (const std::runtime_error& error) {
        element.clearIntegrationPoints();
        std::cerr << "[Assembly] WARNING: part '" << element.part()->name() << "', element "
                  << element.getId() << " (" << element.type()
                  << ") could not initialize integration points: " << error.what() << "\n";
    }
}

void validateNodalThicknessAtIntegrationPoints(const Element& element) {
    const auto* shellElement = dynamic_cast<const ShellElement*>(&element);
    const auto* section = dynamic_cast<const ShellSection*>(element.section());
    if (!shellElement || !section || !section->usesNodalThickness()) return;

    for (int g = 0; g < shellElement->numIntegrationPoints(); ++g) {
        try {
            (void)shellElement->layerThicknessesAtIntegrationPoint(g);
        } catch (const std::exception& error) {
            throw std::runtime_error(
                "invalid NODAL THICKNESS at element " + std::to_string(element.getId()) +
                " in Part '" + element.part()->name() + "': " + error.what());
        }
    }
}

} // namespace

FemModle::FemModle() : output_("out/vtk") {}
FemModle::FemModle(std::string name) : name_(std::move(name)), output_("out/vtk") {}

FemModle::~FemModle() {
    dofManager_.clear();
    for (Node* node : nodes_) node->clearElements();
    // 总装单元可能跨实例引用节点。所有单元与积分点先于各自实例节点销毁。
    for (Part* part : parts_) part->clearElements();
}

// ---------------- 流程 ----------------
bool FemModle::loadFromInp(const std::string& path) {
    std::error_code pathError;
    auto inputPath = std::filesystem::absolute(path, pathError);
    if (pathError) {
        std::cerr << "[FemModle] cannot resolve input path '" << path << "': " << pathError.message() << "\n";
        return false;
    }
    Abaqus_Reader reader;
    if (!reader.read(path, *this)) return false;
    if (!reader.unknownKeywords().empty())
        std::cout << "[FemModle] " << reader.unknownKeywords().size()
                  << " unsupported keyword block(s) kept (see warnings)\n";
    if (name_.empty()) {
        const std::string stem = inputPath.stem().string();
        if (!stem.empty()) setName(stem);
    }
    sets_.rebindOwner(this, Set::Scope::Model, name_);
    for (const auto& part : partStore_) {
        if (part->isDefinition())
            std::cout << "[Parts] source definition Part '" << part->name()
                      << "' released from the calculation model after INP parsing\n";
    }
    partStore_.erase(std::remove_if(partStore_.begin(), partStore_.end(),
                                    [](const auto& part) { return part->isDefinition(); }), partStore_.end());
    try {
        finalizeElements();
    } catch (const std::runtime_error& error) {
        std::cerr << "[Assembly] ERROR: " << error.what() << '\n';
        return false;
    }
    inputFilePath_ = std::move(inputPath);
    return true;
}

void FemModle::buildDemoPlate(int nx, int ny, double lx, double ly) {
    setName("DemoPlate");
    auto nid = [nx](int i, int j) { return j * (nx + 1) + i + 1; };
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i)
            addNode(nid(i, j), lx * i / nx, ly * j / ny);

    Part& part = createPart("PART-PLATE");
    modelGeometryPart_ = &part;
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
    // 阶段 B：对阶段 A 已绑定的模型准备自由度和单元定位向量。
    buildDofManager();

    // 1. 无分析步时结束求解流程。分析开始前检查截面和材料状态。
    // 2. 按 INP 定义顺序遍历 Step，经 SolverFactory 选择对应的求解器。
    // 3. 按作用域解析本步的边界、载荷和输出目标。
    // 4. 初始化本步时间控制。首步使用初始条件，后续步继承上一成功步提交的状态。
    // 5. 由各求解器负责装配、推进和结果输出。显式动力学按 Box 6.1 执行。
    // 6. 一步成功后再推进到下一步。失败时记录分析步和失败原因，停止并向入口报告。
}

const DofManager& FemModle::buildDofManager() {
    dofManager_.build(*this);
    return dofManager_;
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
Node* FemModle::addNode(int id, double x, double y, double z, std::optional<int> externalId,
                        Part* part) {
    // part 只能指向当前模型中的计算 Part，不能把源定义 Part 当作计算网格来加节点。
    if (part && (part->model() != this || part->isDefinition()))
        throw std::invalid_argument("Node scope must be a calculation Part of this model");

    // id 是模型全局号；externalId 保存 INP 原始标签。
    // 未提供 externalId 时，原始标签默认与模型全局号相同。
    int inputId = id;
    if (externalId.has_value()) {
        inputId = externalId.value();
    }

    // 无 Part 或属于默认模型几何 Part 时，按模型级节点处理；其他 Part 按自身网格处理。
    const bool modelScope = !part || part == modelGeometryPart_;
    const Instance* instance = part ? part->instance() : nullptr;
    const Node* scoped = modelScope ? modelNodeByInputId(inputId) : part->findDeclaredNodeByInputId(inputId);

    // 模型全局号已存在：只有它也属于当前作用域的同一个节点时，才允许更新坐标。
    if (Node* existing = findNode(id)) {
        if (scoped != existing)
            throw std::invalid_argument("Model node ID already belongs to another mesh");

        existing->setInputCoordinates(x, y, z);

        // 实例已完成定位时，新坐标需要立即应用实例变换。
        if (instance && instance->placementApplied_) instance->placeNode(*existing);

        // 节点坐标改变后，刷新所有连接单元的积分点状态。
        for (Element* element : existing->elements()) initializeElementState(*element);
        return existing;
    }

    // 同一网格里该 INP 标签已被另一个节点占用。
    if (scoped)
        throw std::invalid_argument("Duplicate INP node label in one mesh");

    // 新节点会改变网格拓扑，先清除可能过期的自由度映射。
    dofManager_.clear();

    auto node = std::make_unique<Node>(id, inputId, x, y, z);
    Node* n = node.get();

    // 实例 Part 拥有实例节点；其他节点由模型统一拥有内存。
    if (instance) part->ownNode(std::move(node));
    else nodeStore_.push_back(std::move(node));

    // 有 Part 时登记到其节点表；若实例已定位，立即变换新节点坐标。
    if (part) part->addNode(n);
    if (instance && instance->placementApplied_) instance->placeNode(*n);

    // 模型级节点建立原始标签索引。
    if (modelScope) modelNodesByInputId_.emplace(inputId, n);

    // 模型索引只用于访问节点容器。节点自由度保持未编号，留给求解器初始化。
    const int localId = static_cast<int>(nodes_.size());
    nodes_.push_back(n);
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

void FemModle::recordInputNodeReference(int modelId, int inputId, const std::string& scope) {
    if (!findNode(modelId)) {
        const auto label = std::to_string(inputId);
        missingInputNodeLabels_.insert_or_assign(modelId, scope.empty() ? label : scope + "." + label);
    }
}

const Node* FemModle::findNode(int id) const {
    const auto it = globalToLocalId_.find(id);
    if (it == globalToLocalId_.end() || it->second < 0 ||
        it->second >= static_cast<int>(nodes_.size())) return nullptr;
    return nodes_[static_cast<size_t>(it->second)];
}

int FemModle::globalIdOf(int localId) const {
    return (localId >= 0 && static_cast<std::size_t>(localId) < nodes_.size())
               ? nodes_[static_cast<std::size_t>(localId)]->getId() : -1;
}

std::vector<int> FemModle::localToGlobalIds() const {
    std::vector<int> ids;
    ids.reserve(nodes_.size());
    for (const Node* node : nodes_) ids.push_back(node->getId());
    return ids;
}

int FemModle::localIdOf(int globalId) const {
    const auto it = globalToLocalId_.find(globalId);
    return it != globalToLocalId_.end() ? it->second : -1;
}

// ---------------- 单元 ----------------
void FemModle::registerElement(Element* elem) {
    if (!elem) return;
    dofManager_.clear();
    elementPtrs_.push_back(elem);
}
void FemModle::replaceElement(Element& previous, Element& replacement) {
    const auto found = std::find(elementPtrs_.begin(), elementPtrs_.end(), &previous);
    if (found == elementPtrs_.end()) throw std::logic_error("Element missing from model registry");
    dofManager_.clear();
    *found = &replacement;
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
Part& FemModle::createPart(const std::string& name, bool definition) {
    if (auto* existing = findPart(name)) return *existing;
    dofManager_.clear();
    partStore_.push_back(std::make_unique<Part>(name, definition));
    Part* p = partStore_.back().get();
    p->setModel(this);
    if (!definition) {
        parts_.push_back(p);
        assembly().registerPart(p);
    }
    return *p;
}
Part* FemModle::findPart(const std::string& name) {
    const auto key = Abaqus_Reader::labelKey(name);
    for (const auto& p : partStore_) if (Abaqus_Reader::labelKey(p->name()) == key) return p.get();
    return assembly().findPart(name);
}
Instance& FemModle::createInstance(const std::string& name, const std::string& sourcePartName) {
    std::string meshName = sourcePartName.empty() ? name : sourcePartName + "@" + name;
    while (findPart(meshName)) meshName += '_';
    auto mesh = std::make_unique<Part>(std::move(meshName));
    mesh->setModel(this);
    if (parts_.size() == parts_.capacity()) parts_.reserve(parts_.size() * 2 + 1);
    dofManager_.clear();
    auto& instance = assembly().registerInstance(name, std::move(mesh));
    parts_.push_back(instance.part());
    if (!sourcePartName.empty()) instance.setSourcePartName(sourcePartName);
    return instance;
}
Part* FemModle::findInstancePart(const std::string& instanceName, const std::string& sourcePartName) const {
    const auto* instance = assembly().findInstance(instanceName);
    return instance && Abaqus_Reader::labelKey(instance->sourcePartName()) == Abaqus_Reader::labelKey(sourcePartName)
               ? instance->part() : nullptr;
}
const Node* FemModle::findInstanceNode(const std::string& instance, const std::string& part, int id) const {
    const auto* mesh = findInstancePart(instance, part);
    return mesh ? mesh->findDeclaredNodeByInputId(id) : nullptr;
}

Part& FemModle::defaultPart() {
    if (!modelGeometryPart_) {
        std::string name = "PART-1";
        while (findPart(name)) name += '_';
        modelGeometryPart_ = &createPart(name);
    }
    return *modelGeometryPart_;
}

// ---------------- 集合 ----------------
NodeSet& FemModle::createNodeSet(const std::string& name) {
    return sets_.createNodeSet(name, this, Set::Scope::Model, name_);
}
ElementSet& FemModle::createElementSet(const std::string& name) {
    return sets_.createElementSet(name, this, Set::Scope::Model, name_);
}
NodeSet* FemModle::findNodeSet(const std::string& name) {
    return sets_.findNodeSet(name);
}
ElementSet* FemModle::findElementSet(const std::string& name) {
    return sets_.findElementSet(name);
}

const Node* FemModle::modelNodeByInputId(int inputId) const {
    const auto found = modelNodesByInputId_.find(inputId);
    return found != modelNodesByInputId_.end() ? found->second : nullptr;
}

const Part* FemModle::setMemberPart(const Set& set, const Set::Member& member) const {
    if (member.instance) return member.instance->part();
    if (member.meshScope == Set::MeshScope::Assembly) return assembly().geometryPart();
    if (member.meshScope == Set::MeshScope::Model) return modelGeometryPart_;
    switch (set.scope()) {
        case Set::Scope::Instance: {
            const auto* instance = static_cast<const Instance*>(set.owner());
            return instance ? instance->part() : nullptr;
        }
        case Set::Scope::Part: return static_cast<const Part*>(set.owner());
        case Set::Scope::Assembly: return assembly().geometryPart();
        case Set::Scope::Step:
            return assembly().name().empty() && assembly().instances().empty()
                       ? modelGeometryPart_ : assembly().geometryPart();
        case Set::Scope::Model: return modelGeometryPart_;
    }
    return nullptr;
}

void FemModle::validateElementSet(const ElementSet& set) const {
    set.requireResolved();
    for (const auto& member : set.members()) {
        const auto* part = setMemberPart(set, member);
        if (!part || part->model() != this || !part->findElement(member.id)) {
            const auto label = (member.instance ? member.instance->name() + "." : std::string{}) +
                               std::to_string(member.id);
            throw std::runtime_error("ELSET '" + set.name() + "' in '" + set.ownerName() +
                                     "' references missing INP element " + label);
        }
    }
}

bool FemModle::elementSetContains(const ElementSet& set, const Element& element) const {
    const auto* part = element.part();
    if (!part || part->model() != this) return false;
    const int id = element.getId();
    if (part->instance() && set.contains(id, part->instance())) return true;
    for (const auto scope : {Set::MeshScope::Owner, Set::MeshScope::Model, Set::MeshScope::Assembly}) {
        const Set::Member member{id, nullptr, scope};
        if (setMemberPart(set, member) == part && set.contains(member)) return true;
    }
    return false;
}

std::vector<const Node*> FemModle::resolveNodeSet(const NodeSet& set) const {
    set.requireResolved();
    std::vector<const Node*> result;
    result.reserve(set.size());
    std::unordered_set<const Node*> visited;
    for (const auto& member : set.members()) {
        const auto* part = setMemberPart(set, member);
        const bool modelScope = !member.instance && (member.meshScope == Set::MeshScope::Model ||
            (member.meshScope == Set::MeshScope::Owner &&
             (set.scope() == Set::Scope::Model || (set.scope() == Set::Scope::Step &&
              assembly().name().empty() && assembly().instances().empty()))));
        const auto* node = modelScope ? modelNodeByInputId(member.id) :
                           part ? part->findDeclaredNodeByInputId(member.id) : nullptr;
        if (!node || findNode(node->getId()) != node)
            throw std::runtime_error("NSET '" + set.name() + "' in '" + set.ownerName() +
                "': missing INP node " + (member.instance ? member.instance->name() + "." : "") +
                std::to_string(member.id));
        if (visited.insert(node).second) result.push_back(node);
    }
    return result;
}

std::vector<const Node*> FemModle::resolveNodeTarget(const std::string& target, const Step* step) const {
    std::string label = Abaqus_Reader::trim(target);
    const bool assemblyQualified = Abaqus_Reader::stripQualifier(label, assembly().name());
    const auto separator = Abaqus_Reader::labelSeparator(label);
    const auto* instance = separator == std::string::npos ? nullptr :
                           assembly().findInstance(label.substr(0, separator));
    if (instance) label.erase(0, separator + 1);

    int id = 0;
    const auto* first = label.data();
    if (!label.empty() && label.front() == '+') ++first;
    const auto* last = label.data() + label.size();
    const auto parsed = std::from_chars(first, last, id);
    if (parsed.ec == std::errc{} && parsed.ptr == last) {
        const auto* geometry = assembly().geometryPart();
        const bool assembled = assemblyQualified || !assembly().name().empty() || !assembly().instances().empty();
        const auto* node = instance ? instance->findNode(id) :
                           assembled ? (geometry ? geometry->findDeclaredNodeByInputId(id) : nullptr) :
                                       modelNodeByInputId(id);
        if (node) return {node};
    } else if (instance) {
        if (const auto* set = instance->findNodeSet(label)) return resolveNodeSet(*set);
    } else {
        if (!assemblyQualified && step) {
            if (const auto* set = step->sets().findNodeSet(label)) return resolveNodeSet(*set);
        }
        if (const auto* set = assembly().sets().findNodeSet(label)) return resolveNodeSet(*set);
        if (!assemblyQualified) {
            if (const auto* set = sets_.findNodeSet(label)) return resolveNodeSet(*set);
        }
    }
    throw std::runtime_error("Unknown INP node or NSET target '" + target + "'");
}

// ---------------- 材料 / 截面 ----------------
Material& FemModle::addMaterial(std::unique_ptr<Material> mat) {
    Material& ref = *mat;
    const auto key = Abaqus_Reader::labelKey(ref.name());
    const auto existing = materials_.find(key);
    if (existing == materials_.end()) {
        materials_.emplace(key, std::move(mat));
        return ref;
    }

    const Material* previous = existing->second.get();
    std::vector<Element*> affected;
    for (Element* element : elementPtrs_) {
        const auto* section = element->section();
        if ((section && section->material() == previous) ||
            std::any_of(element->integrationPoints().begin(), element->integrationPoints().end(),
                        [previous](const auto* point) { return point && point->material() == previous; }))
            affected.push_back(element);
    }

    // 旧历史状态依赖旧材料。先释放旧状态并更新截面，再销毁旧材料。
    for (Element* element : affected) element->clearIntegrationPoints();
    const auto rebind = [&](Section& section) {
        if (section.material() == previous) section.setMaterial(&ref);
    };
    for (const auto& section : assembly().sectionDeclarations()) rebind(*section);
    for (const Part* part : parts_) {
        for (const auto& section : part->sectionStore_) rebind(*section);
        for (const auto& entry : part->resolvedSections_) rebind(*entry.second);
    }
    for (const auto& part : partStore_)
        if (part->isDefinition())
            for (const auto& section : part->sectionStore_) rebind(*section);
    existing->second = std::move(mat);
    for (Element* element : affected) initializeElementState(*element);
    return ref;
}
Material* FemModle::findMaterial(const std::string& name) {
    auto it = materials_.find(Abaqus_Reader::labelKey(name));
    return it == materials_.end() ? nullptr : it->second.get();
}
Section& FemModle::addSection(std::unique_ptr<Section> sec) {
    return assembly().addSectionDeclaration(std::move(sec));
}

std::vector<const Section*> FemModle::sections() const {
    std::vector<const Section*> result;
    for (const Part* part : parts_) {
        const auto local = part->sections();
        result.insert(result.end(), local.begin(), local.end());
    }
    return result;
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
    if (!interaction) return;
    dofManager_.clear();
    interactions_.push_back(std::move(interaction));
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
    ptr->setAssembly(assembly_.get());
    ptr->sets().rebindOwner(ptr, Set::Scope::Step, ptr->name());
    steps_.push_back(ptr);
    return *ptr;
}

// ---------------- 拓扑绑定 ----------------
void FemModle::buildTopology() {
    dofManager_.clear();
    for (Node* n : nodes_) {
        n->clearElements();
        n->setPart(nullptr);
    }

    // 声明归属优先于通过单元邻接推断的归属，避免共享节点被另一 Part 抢占。
    for (Part* part : parts_)
        for (Node* node : part->declaredNodes())
            if (!node->part()) node->setPart(part);

    for (Part* part : parts_) {
        for (Element* elem : part->elements()) {
            const auto count = connectivityNodeCount(elem->type());
            if (!count.allows(elem->numNodes())) {
                std::cerr << "[Assembly] WARNING: part '" << part->name() << "', element "
                          << elem->getId() << " (" << elem->type() << ") requires "
                          << count.minimum;
                if (count.maximum > count.minimum) std::cerr << "-" << count.maximum;
                if (count.maximum == 0) std::cerr << " or more";
                std::cerr << " node(s), got " << elem->numNodes() << "\n";
                elem->setNodePointers({});
                continue;
            }
            std::vector<Node*> ptrs;
            ptrs.reserve(elem->nodeIds().size());
            for (int nid : elem->nodeIds()) {
                Node* n = findNode(nid);
                if (!n) {
                    std::cerr << "[Assembly] WARNING: part '" << part->name() << "', element "
                              << elem->getId() << " (" << elem->type() << ") references missing ";
                    const auto label = missingInputNodeLabels_.find(nid);
                    if (label != missingInputNodeLabels_.end())
                        std::cerr << "INP node " << label->second << " (model node " << nid << ")";
                    else std::cerr << "model node " << nid;
                    std::cerr << "\n";
                    continue;
                }
                if (part->instance() && n->part() != part) {
                    std::cerr << "[Assembly] WARNING: part '" << part->name() << "', element "
                              << elem->getId() << " references a node outside its instance (model node "
                              << nid << ")\n";
                    continue;
                }
                ptrs.push_back(n);
            }
            if (ptrs.size() != elem->nodeIds().size()) ptrs.clear();
            elem->setNodePointers(std::move(ptrs));
            for (Node* n : elem->nodes()) n->addElement(elem);
        }
        part->bindNodes();
    }
}

void FemModle::finalizeElements() {
    for (auto* instance : assembly().instances())
        instance->applyPlacement();
    buildTopology();
    const auto bound = std::count_if(elementPtrs_.begin(), elementPtrs_.end(),
                                     [](const Element* elem) { return elem->topologyBound(); });
    std::cout << "[Assembly] topology bound: " << bound << "/"
              << elementPtrs_.size() << " elements\n";

    // 单元先释放积分点并解除旧绑定，Part 随后才释放上次生成的截面副本。
    for (Element* element : elementPtrs_) {
        element->clearIntegrationPoints();
        element->setSection(nullptr);
    }
    const auto bindMaterial = [&](Section& section) {
        if (!section.materialName().empty()) section.setMaterial(findMaterial(section.materialName()));
    };
    for (const auto& section : assembly().sectionDeclarations()) bindMaterial(*section);
    for (Part* part : parts_) {
        part->resolvedSections_.clear();
        for (const auto& section : part->sectionStore_) bindMaterial(*section);
    }

    std::unordered_set<const ElementSet*> validatedSets;
    const auto includes = [&](const ElementSet* set, const Element& element) {
        if (!set) return false;
        if (validatedSets.insert(set).second) validateElementSet(*set);
        return elementSetContains(*set, element);
    };
    const auto matchesSection = [&](const Element& element, const Section& section) {
        const Part* part = element.part();
        const Instance* owner = part->instance();
        auto name = section.elsetName();
        const Instance* instance = section.instanceScope();
        if (section.assemblyScoped() && !instance) Abaqus_Reader::stripQualifier(name, assembly().name());
        const auto separator = Abaqus_Reader::labelSeparator(name);
        if (!instance && section.assemblyScoped() && separator != std::string::npos)
            instance = assembly().findInstance(name.substr(0, separator));
        if (instance) {
            if (instance != owner || instance->assembly() != &assembly()) return false;
            const auto label = section.instanceScope() ? name : name.substr(separator + 1);
            return includes(instance->findElementSet(label), element);
        }
        if (section.assemblyScoped()) {
            return includes(assembly().sets().findElementSet(name), element);
        }
        const Part* scope = section.part();
        if (scope && scope != part) return false;
        const ElementSet* set = scope ? scope->findElementSet(name) : findElementSet(name);
        // 兼容模型级截面直接引用 Part 集合的既有 INP 文件。
        if (!set && !scope) set = part->findElementSet(name);
        return includes(set, element);
    };

    // 完成截面匹配和集合校验后再写回单元，避免失败时留下部分绑定。
    std::vector<const Section*> assignments;
    assignments.reserve(elementPtrs_.size());
    for (Element* elem : elementPtrs_) {
        auto* part = elem->part();
        const Section* resolved = nullptr;
        int priority = 0;
        const auto consider = [&](const auto& declarations) {
            for (const auto& section : declarations) {
                int candidate = 1; // 模型级 Section
                if (section->part()) {
                    candidate = 2; // Part 级 Section
                }
                if (section->assemblyScoped()) {
                    candidate = 3; // Assembly 级 Section
                }
                if (section->instanceScope()) {
                    candidate = 4; // Instance 级 Section
                }
                if (candidate <= priority || !matchesSection(*elem, *section)) continue;
                resolved = section.get();
                priority = candidate;
            }
        };
        consider(part->sectionStore_);
        consider(assembly().sectionDeclarations());

        // NODAL THICKNESS 只需对启用该选项的壳截面及其壳单元进行检查。
        const auto* nodalThicknessSection = dynamic_cast<const ShellSection*>(resolved);
        const auto* shellElement = dynamic_cast<const ShellElement*>(elem);
        if (nodalThicknessSection && nodalThicknessSection->usesNodalThickness() &&
            shellElement) {
            if (!shellElement->topologyBound())
                throw std::runtime_error(
                    "NODAL THICKNESS section assigned to an unbound shell element");

            for (const Node* node : shellElement->nodes()) {
                if (!node->nodalThickness())
                    throw std::runtime_error(
                        "NODAL THICKNESS missing at INP node " +
                        std::to_string(node->externalId()) + " for element " +
                        std::to_string(elem->getId()) + " in Part '" + part->name() + "'");
            }
        }
        assignments.push_back(resolved);
    }

    int nResolved = 0;
    // 第二阶段：应用第一阶段确定的截面，并初始化每个单元的积分点状态。
    // assignments 与 elementPtrs_ 按相同下标一一对应。
    for (std::size_t i = 0; i < elementPtrs_.size(); ++i) {
        auto* elem = elementPtrs_[i];
        const auto* resolved = assignments[i];
        if (resolved) {
            auto* part = elem->part();
            // 单元所属的计算 Part 已持有该 Section 时直接复用；
            // 否则在该计算 Part 创建本地副本，确保单元引用的 Section 生命周期安全。
            const Section* sectionForPart = nullptr;
            if (resolved->part() == part) {
                sectionForPart = resolved;
            } else {
                sectionForPart = &part->resolveSection(*resolved);
            }
            elem->setSection(sectionForPart);
            ++nResolved;
        }

        // 有截面、材料且拓扑有效时初始化积分点；否则清理积分点状态。
        initializeElementState(*elem);
        // 检查 NODAL THICKNESS 在该壳单元各积分点处是否可用。
        validateNodalThicknessAtIntegrationPoints(*elem);
    }
    // 组装日志：截面/材料/积分点解析完成的单元数
    std::cout << "[Assembly] sections resolved: " << nResolved << "/"
              << elementPtrs_.size() << " elements\n";
}

// ---------------- 摘要 ----------------
void FemModle::summary(std::ostream& os) const {
    const auto writeWrapped = [&os](const std::string& label,
                                    const std::vector<std::string>& values,
                                    std::size_t columns = 6,
                                    std::size_t continuationIndent = 5) {
        os << label << " (" << values.size() << ")";
        if (values.empty()) {
            os << ": (none)\n";
            return;
        }
        os << ":\n";
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (i % columns == 0) os << std::string(continuationIndent, ' ');
            os << values[i];
            if (i % columns == columns - 1 || i + 1 == values.size()) os << "\n";
            else os << "  ";
        }
    };
    os << "========== FEM Model Summary: " << name_ << " ==========\n";
    os << "[Nodes]      " << nodes_.size() << "\n";
    std::size_t assemblyNodeCount = 0;
    for (const Node* n : nodes_)
        if (n && (!n->part() || n->part() == assembly().geometryPart())) ++assemblyNodeCount;
    os << "[Assembly Nodes] " << assemblyNodeCount;
    os << "\n";
    os << "[Elements]   " << elementPtrs_.size() << "\n";
    {
        std::map<std::string, int> byType;
        for (const Element* e : elementPtrs_) ++byType[e->type()];
        std::vector<std::string> typeItems;
        typeItems.reserve(byType.size());
        for (auto& kv : byType) {
            typeItems.push_back(kv.first + "=" + std::to_string(kv.second));
        }
        writeWrapped("   element types", typeItems);
    }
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
        const auto connector = static_cast<std::size_t>(Element::Category::Connector);
        const auto mass = static_cast<std::size_t>(Element::Category::Mass);
        const auto rotaryInertia = static_cast<std::size_t>(Element::Category::RotaryInertia);
        const auto spring = static_cast<std::size_t>(Element::Category::Spring);
        const auto rigid = static_cast<std::size_t>(Element::Category::Rigid);
        const auto gasket = static_cast<std::size_t>(Element::Category::Gasket);
        std::size_t rodCount = 0;
        for (const Element* element : elementPtrs_) {
            if (element && !element->type().empty() && element->type()[0] == 'T') ++rodCount;
        }
        os << "     - Structural: " << (catCount[structural] + catCount[shell] + catCount[beam]) << "\n"
           << "         - Shell: " << catCount[shell] << "\n"
           << "         - Beam: " << catCount[beam] << "\n"
           << "         - Rod/Truss: " << rodCount << "\n";
        os << "     - Special Purpose: " << (catCount[cohesive] + catCount[connector] +
                                              catCount[mass] + catCount[rotaryInertia] +
                                              catCount[spring] + catCount[rigid] + catCount[gasket]) << "\n"
           << "         - Cohesive: " << catCount[cohesive] << "\n"
           << "         - Connector: " << catCount[connector] << "\n"
           << "         - Mass: " << catCount[mass] << "\n"
           << "         - Rotary Inertia: " << catCount[rotaryInertia] << "\n"
           << "         - Spring: " << catCount[spring] << "\n"
           << "         - Rigid: " << catCount[rigid] << "\n"
           << "         - Gasket: " << catCount[gasket] << "\n";
        for (std::size_t i = 0; i < Element::categoryCount(); ++i) {
            const auto category = static_cast<Element::Category>(i);
            if (category == Element::Category::Structural ||
                category == Element::Category::Shell ||
                category == Element::Category::Beam ||
                category == Element::Category::Cohesive ||
                category == Element::Category::Connector ||
                category == Element::Category::Mass ||
                category == Element::Category::RotaryInertia ||
                category == Element::Category::Spring ||
                category == Element::Category::Rigid ||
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
    std::vector<std::pair<std::string, const SetCollection*>> setScopes{{"Model", &sets_}};
    for (const Part* part : parts_) setScopes.emplace_back("Part " + part->name(), &part->sets());
    setScopes.emplace_back("Assembly " + assembly().name(), &assembly().sets());
    for (const Instance* instance : assembly().instances())
        setScopes.emplace_back("Instance " + instance->name(), &instance->sets());
    for (const Step* step : steps_) setScopes.emplace_back("Step " + step->name(), &step->sets());
    const auto writeSets = [&](const char* label, const char* unit, auto selectSets) {
        std::size_t count = 0;
        for (const auto& scope : setScopes) count += (scope.second->*selectSets)().size();
        os << label << count << "\n";
        for (const auto& scope : setScopes)
            for (const auto& entry : (scope.second->*selectSets)())
                os << "   - " << scope.first << ": " << entry.first << " ("
                   << entry.second.size() << " " << unit << ")\n";
    };
    writeSets("[NodeSets]   ", "nodes", &SetCollection::nodeSets);
    writeSets("[ElemSets]   ", "elems", &SetCollection::elementSets);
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
    const auto modelSections = sections();
    os << "[Sections]   " << modelSections.size() << "\n";
    for (const auto* s : modelSections) {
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
        std::vector<std::string> typeItems;
        typeItems.reserve(byType.size());
        for (const auto& kv : byType)
            typeItems.push_back(kv.first + "=" + std::to_string(kv.second));
        writeWrapped("       element types", typeItems, 6, 9);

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
        const auto partSections = p->sections();
        os << "       sections: " << partSections.size();
        if (partSections.empty()) os << "  (none)";
        os << "\n";
        for (const Section* sec : partSections) {
            if (!sec) continue;
            os << "         - " << sec->kind() << "  elset='" << sec->elsetName() << "'";
            if (!sec->materialName().empty()) os << "  material=" << sec->materialName();
            os << "\n";
        }

        // 集合名（Abaqus 的集合名是零件局部的，这里按零件分开展示）
        writeWrapped("       node sets", p->nodeSetNames(), 6, 9);
        writeWrapped("       element sets", p->elementSetNames(), 6, 9);
    }
    os << "[Assembly]   " << (assembly().name().empty() ? "(unnamed)" : assembly().name())
       << ", " << assembly().instances().size() << " instance(s)\n";
    for (const Instance* inst : assembly().instances()) {
        if (!inst) continue;
        os << "   - " << inst->name() << " -> part '"
           << inst->sourcePartName() << "'";
        if (inst->part() && inst->part()->name() != inst->sourcePartName())
            os << ", mesh '" << inst->part()->name() << "'";
        os << "\n";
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


