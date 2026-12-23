#include "FemModle.h"

#include "AdaptiveMesh/AdaptiveMesh.h"
#include "Boundary/BoundaryCondition.h"
#include "Boundary/Load.h"
#include "Interaction/Contact/Surface.h"
#include "../../Core/Section.h"
#include "section/SolidSection.h"
#include "section/BeamSection.h"
#include "Element/Structural/Shell/ShellElement.h"
#include "Materials/MaterialType/ElasticMaterial.h"
#include "Materials/MaterialType/FluidMaterial.h"
#include "../../Core/BulkViscosity.h"
#include "Element/Continuum/Solid/2D/CPS4.h"
#include "../../Reader/Abaqus_Reader.h"
#include "../../Solvers/SolverFactory.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <iomanip>
#include <map>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

namespace DGFEM {
namespace {

using Vector = std::vector<double>;

bool massIdLess(const Element* a, const Element* b) {
    return a->globalElementId() < b->globalElementId();
}

void initializeElementState(Element& element) {
    const Section* section = element.section();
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
    const ShellElement* shellElem = dynamic_cast<const ShellElement*>(&element);
    const Section* section = element.section();
    if (!shellElem || !section || !section->usesNodalThickness()) return;

    for (int g = 0; g < shellElem->numIntegrationPoints(); ++g) {
        try {
            (void)shellElem->layerThicknessesAtIntegrationPoint(g);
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
    Abaqus_Reader reader;
    if (!loadModel(path, reader)) return false;
    if (!reader.unknownKeywords().empty())
        std::cout << "[FemModle] " << reader.unknownKeywords().size()
                  << " unsupported keyword block(s) kept (see warnings)\n";
    return true;
}

bool FemModle::loadModel(const std::string& path, Reader& reader) {
    massReady_ = false;
    std::error_code pathError;
    std::filesystem::path inputPath = std::filesystem::absolute(path, pathError);
    if (pathError) {
        std::cerr << "[FemModle] cannot resolve input path '" << path << "': " << pathError.message() << "\n";
        return false;
    }
    if (!reader.read(path, *this)) return false;
    if (name_.empty()) {
        const std::string stem = inputPath.stem().string();
        if (!stem.empty()) setName(stem);
    }
    sets_.rebindOwner(this, Set::Scope::Model, name_);
    for (const std::unique_ptr<Part>& part : partStore_) {
        if (part->isDefinition())
            std::cout << "[Parts] source definition Part '" << part->name()
                      << "' released from the calculation model after INP parsing\n";
    }
    partStore_.erase(std::remove_if(partStore_.begin(), partStore_.end(),
                                    [](const std::unique_ptr<Part>& part) { return part->isDefinition(); }), partStore_.end());
    try {
        finalizeElements();
        checkAdapt();
        // P46 阶段 A：显式热力模型在输出初始摘要之前完成输入检查。
        if (hasHeatStep()) prepareInput();
    } catch (const std::exception& error) {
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

    ElementSet& all = createElementSet("ALL");
    for (int e = 1; e < eid; ++e) all.add(e);
    NodeSet& left = createNodeSet("LEFT");
    NodeSet& right = createNodeSet("RIGHT");
    for (int j = 0; j <= ny; ++j) { left.add(nid(0, j)); right.add(nid(nx, j)); }

    std::unique_ptr<ElasticMaterial> mat = std::make_unique<ElasticMaterial>("STEEL", 2.1e11, 0.3);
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

bool FemModle::hasHeatStep() const {
    for (const Step* step : steps_)
        if (step->heat().explicitTD) return true;
    return false;
}

// 在装配已完成、自由度尚未建立时绑定。先验证全部归属，再发布回程指针。
void FemModle::bindRigid() {
    std::vector<std::unique_ptr<RigidBody>> bodies;
    std::unordered_set<const Node*> used;
    std::unordered_set<const Element*> owned;
    for (const auto& item : interactions_) {
        auto body = item->makeRigid(*this);
        if (!body) continue;
        if (!used.insert(&body->reference()).second)
            throw std::invalid_argument("rigid body requires one unique reference node");
        for (const Element* el : body->elements()) {
            if (!owned.insert(el).second) throw std::invalid_argument("overlapping rigid elements");
        }
        for (const Node* nd : body->nodes()) {
            if (!used.insert(nd).second) throw std::invalid_argument("overlapping rigid nodes");
        }
        bodies.push_back(std::move(body));
    }
    for (const Node* nd : used) {
        for (const Element* el : nd->elements()) {
            if (el->meshActive() && !owned.count(el))
                throw std::invalid_argument("shared deformable/rigid nodes require a separate coupling");
        }
    }
    bodies_.swap(bodies);
    for (const auto& body : bodies_) {
        body->reference().rigid_ = body.get();
        body->reference().isRef_ = true;
        for (Node* nd : body->nodes()) nd->rigid_ = body.get();
        for (const Element* el : body->elements()) elemById(el->globalElementId()).rigid_ = body.get();
    }
}

void FemModle::prepareInput() {
    buildDofManager();
    heatSlots_.clear();
    for (Node* node : nodes_) {
        if (node->solveDof(Node::kDofTemperature)>0)
            heatSlots_.push_back({node->getId()});
    }
    // 初温按集合的实例归属展开，不能把不同实例的同号节点合并。
    for (const auto& item : initTemp_) {
        const auto targets = resolveNodeTarget(item.first);
        if (targets.empty()) throw std::runtime_error("empty temperature target: " + item.first);
        for (const Node* target : targets) {
            Node* node = findNode(target->getId());
            if (node->solveDof(Node::kDofTemperature)>0)
                node->setInitTemp(item.second);
        }
    }
    if (!hasHeatStep()) return;
    // 仅展开表面、刚体和集合引用。此处不能调用 bindContact 或装配接触力。
    std::unordered_set<std::string> props;
    std::unordered_set<std::string> controls;
    for (const auto& block : dataBlocks_) {
        const auto* ctrl = dynamic_cast<const ControlBlock*>(block.get());
        if (ctrl && ctrl->keyword()=="INITIAL CONDITIONS" &&
            Abaqus_Reader::labelKey(ctrl->options.at("TYPE"))=="VELOCITY") {
            for (const auto& line : ctrl->data()) {
                const auto cols = Abaqus_Reader::splitComma(line);
                const auto targets = resolveNodeTarget(cols.at(0));
                const int comp = std::stoi(cols.at(1))-1;
                double speed;
                if (targets.empty() || !Abaqus_Reader::parseDouble(cols.at(2),speed))
                    throw std::invalid_argument("invalid initial velocity");
                for (const Node* nd : targets) {
                    if (nd->solveDof(comp)<=0) throw std::invalid_argument("inactive initial velocity DOF");
                    findNode(nd->getId())->setDofVel(comp,speed);
                }
            }
        }
        if (ctrl && ctrl->keyword()=="SECTION CONTROLS")
            controls.insert(Abaqus_Reader::labelKey(ctrl->options.at("NAME")));
    }
    for (const auto& inter : interactions_)
        if (inter->keyword()=="SURFACE INTERACTION")
            props.insert(Abaqus_Reader::labelKey(inter->name()));
    for (const auto& inter : interactions_) {
        if (inter->keyword()!="CONTACT PAIR") continue;
        if (inter->data().empty()) throw std::runtime_error("empty contact pair");
        const auto prop = inter->option("INTERACTION");
        if (!prop.empty() && !props.count(Abaqus_Reader::labelKey(prop)))
            throw std::runtime_error("unknown interaction " + prop);
        const int index = inter->stepIndex();
        const Step* scope = index<0 ? nullptr : steps_.at(index);
        for (const auto& line : inter->data()) {
            const auto cols = Abaqus_Reader::splitComma(line);
            if (cols.size()<2) throw std::runtime_error("missing contact surfaces");
            loadFaces(cols[0],scope);
            loadFaces(cols[1],scope);
        }
    }
    for (const Step* step : steps_)
        for (const auto& film : step->heat().films) loadFaces(film.surface,step);
    if (heatSlots_.empty()) throw std::runtime_error("no active temperature degrees of freedom");
    for (const Element* elem : elementPtrs_) {
        if (!elem->hasHeat()) continue;
        const auto* sec = elem->section();
        const auto* solid = dynamic_cast<const SolidSection*>(sec);
        if (solid && !solid->control().empty() && !controls.count(Abaqus_Reader::labelKey(solid->control())))
            throw std::runtime_error("unknown section control " + solid->control());
        if (!sec || !sec->material())
            throw std::runtime_error("unbound thermal section/material: " + elem->part()->name());
    }
}

void FemModle::run() {
    if (std::any_of(steps_.begin(), steps_.end(), [](const Step* s) { return s->heat().weldSource.has_value(); }))
        bindSysWeldSolvers(*this);
    contact_.clear();
    // 启动前检查整个分析，避免在中途才发现尚未实现的焊接工艺。
    if (!hasHeatStep()) {
        for (const auto* st : steps_)
            if (st->heat().filmNew) throw std::runtime_error("SFILM requires a thermal step");
        for (const auto& item : interactions_)
            if (item->keyword()=="RIGID BODY")
                throw std::runtime_error("rigid body dynamics currently requires a coupled explicit step");
    }
    if (hasHeatStep()) {
        for (const auto& item : interactions_) {
            const auto& key = item->keyword();
            if (key!="RIGID BODY" && key!="SURFACE" && key!="CONTACT PAIR" &&
                key!="SURFACE INTERACTION" && key!="SURFACE BEHAVIOR" && key!="FRICTION" &&
                key!="CONTACT OUTPUT" && key!="CONTACT DAMPING" && key!="GAP HEAT GENERATION")
                throw std::runtime_error("unsupported coupled interaction: "+item->keyword());
        }
        if (!adaptCfg_.empty()) throw std::runtime_error("thermal AMR is not supported");
        for (const auto& rule : massScalings_)
            if (!rule->variable()) throw std::runtime_error("fixed mass scaling is not supported for coupled solids");
        for (const Step* st : steps_) {
            if (!st->heat().explicitTD || !st->nlgeom())
                throw std::runtime_error("expected explicit NLGEOM thermal steps");
        }
        for (const auto* el : elementPtrs_) {
            if (!el->meshActive()) continue;
            if (!el->hasHeat() || !el->section() || !el->section()->material() ||
                !el->section()->material()->thermalSolid())
                throw std::runtime_error("coupled solver requires supported thermomechanical solids");
        }
    }

    // 同一实例跨 Step 复用邻接与细化树。
    for (const auto& cfg : adaptCfg_) {
        if (!cfg.enabled) continue;
        Part* part = assembly().findInstance(cfg.instName)->part();
        if (!part->edgeReady()) initAdapt(*part);
    }
    buildDofManager();
    scale_.reset(*this);
    stepEnergy_ = {};
    output_.beginAnalysis();

    double duration = 0.0;
    for (const Step* step : steps_) duration += step->timePeriod();
    timeControl_->setAnalysisEnd(duration);

    ExplicitStatus& status = output_.explicitStatus();
    bool statusOn = false;
    double startTime = 0.0;
    std::size_t stepNo = 0;
    for (Step* step : steps_) {
        try {
            if (!statusOn && step->type() == Step::Type::ExplicitDynamic) {
                status.start();
                statusOn = true;
            }
            if (!step->solver()) {
                step->setSolver(createSolver(step->type()));
            }
            if (!step->solver()) {
                throw std::runtime_error("no solver for " + step->typeName());
            }

            timeControl_->beginStep(step->timePeriod(), startTime);
            step->setTimeControl(timeControl_.get());
            output_.beginStep(++stepNo);

            step->solver()->solve(*this, *step);
            startTime += step->timePeriod();
        } catch (const std::exception& error) {
            status.finish(false);
            throw std::runtime_error("Step '" + step->name() + "': " + error.what());
        }
    }
    status.finish(true);
}

const AdaptiveMesh& FemModle::initAdapt(Part& part) {
    if (part.model() != this || !part.instance() || part.instance()->assembly() != &assembly())
        throw std::invalid_argument("adaptive initialization requires an instance Part in this model");

    if (!adapt_) adapt_ = std::make_unique<AdaptiveMesh>();
    if (!part.edgeReady()) adapt_->buildEdges(part);
    return *adapt_;
}

const Element* FemModle::adaptStep(const Step& step) {
    if (!adapt_) return nullptr;
    return adapt_->advance(*this, step);
}

void FemModle::checkAdapt() {
    std::unordered_map<const Step*, std::unordered_set<const Element*>> used;
    for (auto& cfg : adaptCfg_) {
        const Instance* inst = assembly().findInstance(cfg.instName);
        if (!inst) throw std::runtime_error("unknown adaptive instance '" + cfg.instName + "'");
        if (!cfg.stepName.empty()) {
            const auto key = Abaqus_Reader::labelKey(cfg.stepName);
            const Step* match = nullptr;
            for (const Step* step : steps_) {
                if (Abaqus_Reader::labelKey(step->name()) != key) continue;
                if (match) throw std::runtime_error("ambiguous adaptive step '" + cfg.stepName + "'");
                match = step;
            }
            if (!match || match->type() != Step::Type::ExplicitDynamic)
                throw std::runtime_error("adaptive STEP must name an explicit step: '" + cfg.stepName + "'");
        }

        const Part* part = inst->part();
        const ElementSet* set = part->findElementSet(cfg.elset);
        if (!set || set->empty())
            throw std::runtime_error("missing or empty adaptive ELSET '" + cfg.instName + "." + cfg.elset + "'");
        validateElementSet(*set);
        bool needPeeq = false;
        for (const auto& r : cfg.refine) if (r.method=="MAX IP PEEQ") needPeeq=true;
        for (const auto& r : cfg.coarsen) if (r.method=="PEEQ JUMP") needPeeq=true;
        bool shellRule = false;
        for (const auto& rule : cfg.refine)
            if (rule.method == "ANGLE CHANGE" || rule.method == "THICKNESS CHANGE") shellRule = true;
        for (const auto& rule : cfg.coarsen)
            if (rule.method == "ANGLE CHANGE" || rule.method == "THICKNESS CHANGE") shellRule = true;

        for (const auto& member : set->members()) {
            if (setMemberPart(*set, member) != part)
                throw std::runtime_error("adaptive ELSET contains an element outside instance '" +
                                         cfg.instName + "'");
            const Element* elem = part->findElement(member.id);
            if (shellRule && elem->category() != Element::Category::Shell) {
                if (cfg.enabled)
                    std::cerr << "[AdaptiveMesh] skipping '" << cfg.instName << "." << cfg.elset
                              << "': shell criterion is incompatible with element " << elem->getId()
                              << " (" << elem->type() << ")\n";
                cfg.enabled = false;
            }
            if (elem->type()!="S4R" || !elem->integrationPointsValid() ||
                !elem->materialPointCount() || (needPeeq && !elem->integrationPoint(0)->equivalentPlasticStrain())) {
                if (cfg.enabled) std::cerr << "[AMR] disabled incompatible S4R region "
                                           << cfg.instName << "." << cfg.elset << '\n';
                cfg.enabled=false;
            }
            if (elem->type() == "S4R" && cfg.maxLevel > 3)
                throw std::runtime_error("S4R adaptive MAX LEVEL must be at most 3");
        }
        if (!cfg.enabled) continue;
        for (const Step* step : steps_) {
            if (step->type() != Step::Type::ExplicitDynamic) continue;
            if (!cfg.stepName.empty() && Abaqus_Reader::labelKey(cfg.stepName) !=
                Abaqus_Reader::labelKey(step->name())) continue;
            for (const auto& member : set->members()) {
                const Element* root = part->findElement(member.id);
                if (root->type() != "S4R" || cfg.freq <= 0)
                    throw std::runtime_error("adaptivity requires S4R and a positive frequency");
                if (!used[step].insert(root).second)
                    throw std::runtime_error("overlapping adaptive regions in " + step->name() +
                                             " on " + cfg.instName + "." + cfg.elset);
            }
        }
    }
}

void FemModle::writeAdapt(std::ostream& out) const {
    for (const auto& cfg : adaptCfg_) cfg.writeInp(out);
}

void FemModle::writeAdapt(const std::filesystem::path& path) const {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot open adaptive configuration file '" + path.string() + "'");
    writeAdapt(out);
    out.close();
    if (!out) throw std::runtime_error("cannot write adaptive configuration file '" + path.string() + "'");
}

const DofManager& FemModle::buildDofManager() {
    if (hasHeatStep() && bodies_.empty()) bindRigid();
    stepBCs_.clear();
    bcStep_ = nullptr;
    loadStep_ = nullptr;
    boundLoads_.clear();
    dofManager_.build(*this);
    return dofManager_;
}

const DofManager& FemModle::buildAdaptiveDofs() {
    // 增量快照按旧求解槽保存，拓扑提交后不能继续使用。
    dofStart_.clear();
    return buildDofManager();
}

void FemModle::setMeshActive(Node& node, bool active) {
    if (findNode(node.getId()) != &node)
        throw std::invalid_argument("mesh activation requires a node registered in this model");
    if (node.active_ == active) return;

    node.active_ = active;
    if (node.owningPart_) node.owningPart_->edgeReady_ = false;
    dofManager_.invalidate();
    if (!active) {
        // 清除装配缓存，保留节点的位移、速度和历史拓扑。
        node.mass_.fill(0.);
        node.clearForce();
    }
}

void FemModle::setMeshActive(Element& elem, bool active) {
    const auto loc = elementLocation(elem.globalElementId());
    if (!loc || loc->part->elements()[loc->localIndex] != &elem)
        throw std::invalid_argument("mesh activation requires an element registered in this model");
    if (elem.active_ == active) return;

    elem.active_ = active;
    elem.part()->edgeReady_ = false;
    // 休眠时保留自由度记录，提交后统一刷新活动布局。
    dofManager_.invalidate();
}

void FemModle::checkMass() const {
    // 质量组装依赖已建立的自由度布局。
    if (!dofManager_.ready()) throw std::runtime_error("mass assembly requires a DOF layout");
    // 温度有独立的热容量，绝不计入力学质量。
    const bool heat = hasHeatStep();
    const std::size_t nDof = dofManager_.numDofs();
    for (std::size_t i = 0; i < nDof; ++i) {
        int eq;   // 全局方程号，从 1 开始
        int comp; // 节点内部自由度槽位，从 0 开始
        const DofManager::NodeDof* dof; // 该方程对应的节点及分量

        eq = static_cast<int>(i + 1);
        dof = dofManager_.activeDof(eq);
        comp = dof->component;
        if (heat && comp==Node::kDofTemperature) continue;
        if (comp >= Node::kNDof) {
            throw std::runtime_error("explicit mechanics received a non-mechanical DOF");
        }
    }

}

void FemModle::addMass(const Element& elem, std::vector<Node::Mass>& mass,
                      const std::unordered_map<int, std::size_t>* slots) const {
    for (const Node* node : elem.nodes()) {
        if (!node || !node->meshActive()) {
            throw std::runtime_error("active element references a dormant or missing mass node");
        }
    }
    const auto& layout = dofManager_.layout(elem);
    const auto terms = elem.massTerms();
    const std::size_t nTerm = terms.size();
    if (nTerm != layout.entries.size()) {
        throw std::runtime_error("mass size does not match the element DOF layout");
    }

    for (std::size_t i = 0; i < nTerm; ++i) {
        const auto& entry = layout.entries[i];
        if (entry.component==Node::kDofTemperature && terms[i]==0.) continue;
        const Node* node = elem.node(static_cast<int>(entry.nodeIndex));
        const int id = node->getId();
        if (slots) {
            const auto dst = slots->find(id);
            if (dst == slots->end()) continue;
            node->sumMass(mass[dst->second], entry.component, terms[i]*elem.massScale());
        } else {
            const auto dst = globalToLocalId_.at(id);
            node->sumMass(mass[static_cast<std::size_t>(dst)], entry.component, terms[i]*elem.massScale());
        }
    }
}

void FemModle::assembleMass(bool initRigid) {
    checkMass();
    const std::size_t nNodes = nodes_.size();
    // 在缓冲区装配，全部单元成功后才替换正式质量。
    std::vector<Node::Mass> mass(nNodes);
    for (const Part* part : parts_) {
        for (const Element* elem : part->elements()) {
            if (elem->meshActive() && !elem->rigid()) addMass(*elem, mass);
        }
    }
    if (initRigid) for (const auto& body : bodies_) body->initMass(dofManager_);
    for (std::size_t i = 0; i < nNodes; ++i) nodes_[i]->swapMass(mass[i]);
    massReady_ = true;
}

void FemModle::updateMass(const std::vector<const Element*>& changed) {
    if (changed.empty()) return;
    // 保留悬挂点的物理对角质量，约束动力学在加速度阶段处理。
    // 尚未明确缩放后的影响范围时使用全量装配。
    bool scaled = !massScalings_.empty();
    for (const Step* step : steps_) {
        if (!step->massScalings().empty()) scaled = true;
    }
    if (!massReady_ || scaled || !bodies_.empty()) {
        assembleMass();
        return;
    }
    checkMass();

    std::vector<int> ids; // 变更单元影响的节点号，包含将要休眠的节点
    for (const Element* elem : changed) {
        if (!elem || !elem->topologyBound()) {
            throw std::invalid_argument("mass update requires bound elements from this model");
        }
        const auto loc = elementLocation(elem->globalElementId());
        if (!loc || loc->part->elements()[loc->localIndex] != elem) {
            throw std::invalid_argument("mass update requires bound elements from this model");
        }
        ids.insert(ids.end(), elem->nodeIds().begin(), elem->nodeIds().end());
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());

    std::vector<Node*> nodes; // 缓冲槽对应的正式节点
    std::unordered_map<int, std::size_t> slots;
    std::vector<const Element*> elems; // 向受影响节点贡献质量的活动单元
    for (int id : ids) {
        Node* node = findNode(id);
        if (!node) throw std::invalid_argument("mass update references an unregistered node");
        slots.emplace(id, nodes.size());
        nodes.push_back(node);
        for (const Part* part : parts_) part->getMassEl(id, elems);
    }
    std::sort(elems.begin(), elems.end(), massIdLess);
    elems.erase(std::unique(elems.begin(), elems.end()), elems.end());

    const std::size_t nNodes = nodes.size();
    std::vector<Node::Mass> mass(nNodes);
    for (const Element* elem : elems) addMass(*elem, mass, &slots);
    for (std::size_t i = 0; i < nNodes; ++i) nodes[i]->swapMass(mass[i]);
}

const Element& FemModle::getForce(const Step& step, TimeControl* clock) {
    const Element* crit = assembleForces(step,clock);
    if (!crit) throw std::runtime_error("no mechanical critical element");
    acceptContact();
    return *crit;
}

const Element* FemModle::assembleForces(const Step& step, TimeControl* clock) {
    if (!clock) throw std::runtime_error("force assembly requires a time controller");
    if (!dofManager_.ready()) throw std::runtime_error("force assembly requires a DOF layout");
    // 每次装配前清零节点内力、外力和阻尼力。
    for (Node* node : nodes_) node->clearForce();

    getExtForce(step, clock);

    double critDt = std::numeric_limits<double>::infinity();
    double rawDt = critDt;
    const Element* critElem = nullptr; // 控制补偿后目标步长的单元

    // 按计算 Part 遍历单元。
    for (Part* part : parts_) {
        for (Element* element : part->elements()) {
            if (!element->meshActive() || element->rigid()) continue;
            double elemDt = 0.; // 单元返回补偿前的步长，供全模型统计
            const double target = element->getTimeInc(step, *clock, &elemDt);
            if (!std::isfinite(elemDt) || elemDt <= 0. || !std::isfinite(target) || target <= 0.)
                throw std::runtime_error("invalid time increment for global element " +
                                         std::to_string(element->globalElementId()));
            element->elemDt_ = target;
            rawDt = std::min(rawDt, elemDt);
            if (target < critDt) {
                critDt = target;
                critElem = element;
            }
            element->getIntForce(step, clock);
        }
    }

    // 全刚体热模型没有弹性波限制，交由热稳定上限与用户步长控制。
    if (!critElem && bodies_.empty()) throw std::runtime_error("no active element supplied a time increment");

    // 接触和单元刚度共同限制稳定增量。保留原单元作为单元侧的控制者。
    const double mechDt = critDt;
    double contDt = 0.;
    if (contact_.active()) {
        const double dt = clock->currentTime()>0. ? clock->usedDt() : 0.;
        const auto* bulk = step.bulkViscosity();
        const double visc = bulk ? bulk->linear() : BulkViscosity{}.linear();
        const double freq2 = contact_.assemble(dt,visc);
        if (freq2>0.) {
            // 用频率合成，兼容仅有刚体时无限大的机械步长。
            const double freq = .5*std::sqrt(freq2);
            contDt = 1./freq;
            critDt = 1./std::hypot(1./critDt,freq);
            rawDt = 1./std::hypot(1./rawDt,freq);
        }
    }
    scale_.limits(mechDt,contDt);
    clock->setDt(critDt, rawDt);
    return critElem;
}

void FemModle::getExtForce(const Step& step, TimeControl* clock) {
    if (!clock || !dofManager_.ready())
        throw std::runtime_error("external force assembly requires a clock and a DOF layout");
    if (loadStep_ != &step) bindExtLoads(step);

    for (const BoundLoad& load : boundLoads_) {
        double magnitude = load.magnitude;
        if (load.amp) {
            double time = load.endTime.value_or(clock->currentTime());
            if (load.amp->timeMode() == Amplitude::TimeMode::TotalTime) {
                time = clock->analysisTime();
            }
            const double value = load.amp->evaluate(time);
            if (load.amp->valueMode() == Amplitude::ValueMode::Absolute) {
                magnitude = value;
            } else {
                magnitude *= value;
            }
        }
        if (!std::isfinite(magnitude))
            throw std::runtime_error("non-finite external load magnitude");

        for (Node* node : load.nodes) node->addExtForce(load.comp, magnitude);
        for (const LoadFace& target : load.faces) {
            if (!target.elem || !target.elem->meshActive()) {
                throw std::runtime_error(
                    "external load binding references an inactive element; rebind after mesh change");
            }
            try {
                target.elem->getExtForce(*load.dist, target.face, magnitude, step.nlgeom());
            } catch (const std::exception& error) {
                throw std::runtime_error(load.dist->kind() + " '" + load.dist->target() +
                    "', Part '" + target.elem->part()->name() + "', element " +
                    std::to_string(target.elem->getId()) + ": " + error.what());
            }
        }
    }
}

void FemModle::bindExtLoads(const Step& step) {
    struct ScopedLoad {
        const Load* load;
        const Step* scope;
    };
    // 用原始目标标识续接或替换载荷。不同目标重叠时，节点力仍分别累加。
    using LoadKey = std::tuple<std::string, std::string, std::string, int>;
    using LoadMap = std::map<LoadKey, std::vector<ScopedLoad>>;
    LoadMap active;
    const auto apply = [&](const std::vector<std::unique_ptr<Load>>& loads, const Step* scope) {
        for (const std::unique_ptr<Load>& load : loads) {
            if (!dynamic_cast<const LoadReset*>(load.get())) continue;
            for (auto it = active.begin(); it != active.end();) {
                if (std::get<0>(it->first) == load->kind()) it = active.erase(it);
                else ++it;
            }
        }

        LoadMap declared;
        for (const std::unique_ptr<Load>& load : loads) {
            if (dynamic_cast<const LoadReset*>(load.get())) continue;
            const ConcentratedLoad* nodal = dynamic_cast<const ConcentratedLoad*>(load.get());
            const DistributedLoad* dist = dynamic_cast<const DistributedLoad*>(load.get());
            std::string label;
            int dof = 0;
            if (!nodal && !dist) throw std::runtime_error("unsupported external load " + load->kind());
            if (dist) label = Abaqus_Reader::labelKey(dist->label());
            if (nodal) dof = nodal->dof();
            const LoadKey key{load->kind(), Abaqus_Reader::labelKey(load->target()), label, dof};
            declared[key].push_back({load.get(), scope});
        }
        for (auto& [key, records] : declared) {
            const auto old = active.find(key);
            if (old != active.end() && old->second.size() > 1)
                throw std::runtime_error("redefining multiple loads on the same target requires OP=NEW");
            active[key] = std::move(records);
        }
    };

    apply(loads_, nullptr);
    const auto current = std::find(steps_.begin(), steps_.end(), &step);
    if (current == steps_.end()) {
        apply(step.loads(), &step);
    } else {
        for (auto it = steps_.begin(); it != current + 1; ++it) apply((*it)->loads(), *it);
    }

    std::vector<BoundLoad> bound;
    for (const auto& entry : active) {
        for (const ScopedLoad& spec : entry.second) {
            BoundLoad load;
            const Load& raw = *spec.load;
            if (!raw.amplitudeName().empty()) {
                load.amp = findAmplitude(raw.amplitudeName());
                if (!load.amp) throw std::runtime_error("unknown load amplitude '" + raw.amplitudeName() + "'");
                const Step* source = spec.scope;
                if (!source) {
                    source = &step;
                    if (current != steps_.end()) source = steps_.front();
                }
                if (source != &step && load.amp->timeMode() == Amplitude::TimeMode::StepTime)
                    load.endTime = source->timePeriod();
            }
            if (const ConcentratedLoad* nodal = dynamic_cast<const ConcentratedLoad*>(&raw)) {
                const int dof = nodal->dof();
                if (dof < 1 || dof > Node::kNDof)
                    throw std::runtime_error("CLOAD requires a mechanical DOF");
                load.comp = Node::dofIndexFromAbaqusNumber(dof);
                load.magnitude = nodal->magnitude();
                const auto targets = resolveNodeTarget(raw.target(), spec.scope);
                if (targets.empty()) throw std::runtime_error("empty CLOAD target '" + raw.target() + "'");
                for (const Node* node : targets) {
                    if (!node->meshActive()) continue;
                    const int eq = node->solveDof(Node::dofIndexFromAbaqusNumber(dof));
                    if (node->rigid() && !node->rigidRef() && dof<=Node::kNDofTrans) {
                        load.nodes.push_back(findNode(node->getId()));
                        continue;
                    }
                    if (eq < 1) throw std::runtime_error("inactive CLOAD DOF on '" + raw.target() + "'");
                    load.nodes.push_back(dofManager_.activeDof(eq)->node);
                }
            } else {
                load.dist = static_cast<const DistributedLoad*>(&raw);
                load.magnitude = load.dist->magnitude();
                if (load.dist->surface())
                    load.faces = loadFaces(raw.target(), spec.scope);
                else
                    for (const Element* elem : resolveElementTarget(raw.target(), spec.scope))
                        load.faces.push_back({elem, {}});
                load.faces.erase(std::remove_if(load.faces.begin(), load.faces.end(),
                    [](const LoadFace& face) { return !face.elem->meshActive(); }), load.faces.end());
            }
            bound.push_back(std::move(load));
        }
    }
    boundLoads_ = std::move(bound);
    loadStep_ = &step;
}

void FemModle::rebindMeshDependentInteractions(const Step& step) {
    stepBCs_ = nodeBCs(step);
    bcStep_ = &step;
    // Resolve the original definitions against the committed active topology.
    bindContact(step);
    bindExtLoads(step);
}

// ---------------- 显式节点推进 ----------------

void FemModle::constrainAccel() {
    if (adapt_ && !adapt_->hangingNodes().empty()) adapt_->enforce(*this);
}

void FemModle::calcAccel() {
    if (!dofManager_.ready()) {
        throw std::runtime_error("acceleration requires a DOF layout");
    }

    Vector accel;
    calcTrialAccel(accel);

    // 所有自由分量计算通过后，一次写回，避免异常时只更新部分节点。
    for (std::size_t i = 0; i < accel.size(); ++i) {
        if (nodeBC(i)) continue;
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        if (dof.component==Node::kDofTemperature || dof.node->rigid()) continue;
        dof.node->setDofAccel(dof.component, accel[i]);
    }
}

void FemModle::calcTrialAccel(Vector& accel) const {
    if (!dofManager_.ready())
        throw std::runtime_error("acceleration requires a DOF layout");
    accel.assign(dofManager_.numDofs(), 0.0);
    for (const Node* node : nodes_) {
        if (!node->meshActive() || node->rigid()) continue;
        for (int comp = 0; comp < Node::kNDof; ++comp) {
            const int eq = node->solveDof(comp);
            if (eq <= 0) continue;

            const std::size_t index = static_cast<std::size_t>(eq - 1);
            if (nodeBC(index)) continue;
            accel[index] = node->forceAccel(comp);
        }
    }
}

bool FemModle::useDrive(const Node& node) const {
    return node.rigidRef() || (bcStep_ && bcStep_->heat().explicitTD);
}

// 位移幅值在直线段内直接取斜率，避免大转角、小时间步下二次差分放大舍入误差。
std::optional<double> FemModle::driveRate(const BoundaryCondition& bc, double start,
                                          double end, const TimeControl& clock) {
    if (bc.isVelocity()) return std::nullopt;
    if (bc.amplitudeName().empty()) return 0.;
    const auto* amp = findAmplitude(bc.amplitudeName());
    if (!amp) throw std::runtime_error("unknown amplitude "+bc.amplitudeName());
    if (amp->timeMode()==Amplitude::TimeMode::TotalTime) {
        start += clock.stepStart();
        end += clock.stepStart();
    } else if (heldTime_.count(&bc)) return 0.;
    const auto rate = amp->linearRate(start,end);
    if (!rate || amp->valueMode()==Amplitude::ValueMode::Absolute) return rate;
    return *rate*bc.value();
}

void FemModle::initAccelBC(const TimeControl* clock) {
    if (!clock || clock->currentTime() != 0.0 || !dofManager_.ready() || !bcStep_) {
        throw std::runtime_error("initial boundary acceleration requires an initialized step");
    }
    const double dt = clock->nextDt();
    const double halfDt = 0.5 * dt;
    if (halfDt <= 0.0) throw std::runtime_error("first half increment is too small");

    for (std::size_t i = 0; i < stepBCs_.size(); ++i) {
        const BoundaryCondition* bc = stepBCs_[i];
        if (!bc) continue;
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        if (dof.component==Node::kDofTemperature) continue;
        Node& node = *dof.node;
        const int comp = dof.component;
        if (useDrive(node)) {
            const auto rate = driveRate(*bc,0.,dt,*clock);
            if (rate) {
                node.setDofVel(comp,*rate);
                node.setDofVelHalf(comp,*rate);
                node.setDofAccel(comp,0.);
                continue;
            }
        }
        const double start = useDrive(node) && !bc->isVelocity() ? bcValue(*bc,0.,*clock) : node.dof(comp);
        const double halfVel = halfBCVel(*bc, start, halfDt, dt, dt, *clock);
        // 反解 Box 6.1 的第一半步速度更新，保留步初速度 v^0。
        const double accel = Node::accelFromVel(node.dofVel(comp), halfVel, halfDt);
        if (!std::isfinite(accel)) throw std::runtime_error("non-finite initial boundary acceleration");
        node.setDofAccel(comp, accel);
    }
}

void FemModle::updataHalfVel(const TimeControl* clock) {
    if (!clock) throw std::runtime_error("half-step velocity requires a time controller");
    const double halfDt = clock->halfDt();
    if (!std::isfinite(halfDt) || halfDt <= 0.0) {
        throw std::runtime_error("half-step velocity requires a positive finite half increment");
    }
    if (!dofManager_.ready()) {
        throw std::runtime_error("half-step velocity requires a DOF layout");
    }
    for (Node* node : nodes_) {
        if (!node->meshActive()) continue;
        if (!node->hanging() && (!node->rigid() || node->rigidRef())) node->updateHalfVel(halfDt);
    }
}

void FemModle::applyHalfVBC(const TimeControl* clock, const Step& step) {
    if (!clock || clock->currentTime() <= 0.0 ||
        !std::isfinite(clock->usedDt()) || clock->usedDt() <= 0.0) {
        throw std::runtime_error("half-step boundary conditions require an updated time controller");
    }
    if (!dofManager_.ready() || bcStep_ != &step) {
        throw std::runtime_error("half-step boundary conditions require the initialized analysis step");
    }

    const double dt = clock->usedDt();
    const double midTime = clock->halfTime();
    const double endTime = clock->currentTime();
    for (std::size_t i = 0; i < stepBCs_.size(); ++i) {
        const BoundaryCondition* bc = stepBCs_[i];
        if (!bc) continue;
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        if (dof.component==Node::kDofTemperature) continue;
        const int comp = dof.component;
        // 新步的幅值可从零开始。只施加本增量内的变化，避免强制回到零位。
        if (useDrive(*dof.node)) {
            const auto rate = driveRate(*bc,endTime-dt,endTime,*clock);
            if (rate) {
                dof.node->setHalfVel(comp,*rate);
                continue;
            }
        }
        const double disp = useDrive(*dof.node) && !bc->isVelocity()
            ? bcValue(*bc,endTime-dt,*clock) : dof.node->dof(comp);
        const double vel = halfBCVel(*bc, disp, midTime, endTime, dt, *clock);
        dof.node->setHalfVel(comp, vel);
    }
    if (adapt_) adapt_->motion(*this,true);
}

double FemModle::halfBCVel(const BoundaryCondition& bc, double disp, double midTime,
                          double endTime, double dt, const TimeControl& clock) {
    // 速度边界取半步时刻。位移边界用步末目标反算半步速度。
    double mid = 0.0;
    double end = 0.0;
    if (bc.isVelocity()) {
        mid = bcValue(bc, midTime, clock);
    } else {
        end = bcValue(bc, endTime, clock);
    }
    return bc.halfVel(mid, end, disp, dt);
}

void FemModle::updataDisp(const TimeControl* clock) {
    if (!clock) throw std::runtime_error("displacement update requires a time controller");
    const double dt = clock->usedDt();
    if (!std::isfinite(dt) || dt <= 0.0) {
        throw std::runtime_error("displacement update requires a positive finite time increment");
    }
    if (!dofManager_.ready()) {
        throw std::runtime_error("displacement update requires a DOF layout");
    }

    saveIncrState();
    const bool nlgeom = bcStep_ && bcStep_->nlgeom();
    for (Node* node : nodes_) {
        if (!node->meshActive()) continue;
        if (!node->hanging() && (!node->rigid() || node->rigidRef())) node->updateDisp(dt, nlgeom);
    }
    for (const auto& body : bodies_) body->move(dt);
    if (adapt_) adapt_->motion(*this,true);
}

void FemModle::applyAccelBC(const TimeControl* clock) {
    if (!clock || !std::isfinite(clock->usedDt()) || clock->usedDt() <= 0.0 ||
        !dofManager_.ready()) {
        throw std::runtime_error("boundary acceleration requires an advanced clock and a DOF layout");
    }

    const double dt = clock->usedDt();
    for (std::size_t i = 0; i < stepBCs_.size(); ++i) {
        const BoundaryCondition* bc = stepBCs_[i];
        if (!bc) continue;
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        if (dof.component==Node::kDofTemperature) continue;
        Node& node = *dof.node;
        const int comp = dof.component;
        const double endVel = fullBCVel(*bc, node, comp, *clock);
        const double accel = Node::accelFromVel(node.dofVel(comp), endVel, dt);
        if (!std::isfinite(accel)) throw std::runtime_error("non-finite boundary acceleration");
        node.setDofAccel(comp, accel);
    }
}

void FemModle::updataVel(const TimeControl* clock) {
    if (!clock || !std::isfinite(clock->usedDt()) || clock->usedDt() <= 0.0 ||
        !dofManager_.ready()) {
        throw std::runtime_error("full-step velocity requires an advanced clock and a DOF layout");
    }

    const double halfDt = clock->halfDt();
    for (std::size_t i = 0; i < dofManager_.numDofs(); ++i) {
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        if (dof.component==Node::kDofTemperature) continue;
        Node& node = *dof.node;
        const int comp = dof.component;
        const BoundaryCondition* bc = nodeBC(i);
        const double halfVel = node.dofVelHalf(comp);
        double vel = 0.0;
        if (bc) {
            vel = fullBCVel(*bc, node, comp, *clock);
        } else {
            vel = Node::advanceVel(halfVel, node.dofAccel(comp), halfDt);
        }
        if (!std::isfinite(vel)) throw std::runtime_error("non-finite full-step velocity");
        node.setDofVel(comp, vel);
    }
    if (adapt_) adapt_->motion(*this,false);
}

double FemModle::fullBCVel(const BoundaryCondition& bc, const Node& node, int comp,
                          const TimeControl& clock) {
    if (useDrive(node)) {
        const double t = clock.currentTime();
        const auto rate = driveRate(bc,t-clock.usedDt(),t,clock);
        if (rate) return *rate;
    }
    double mid = 0.0;
    double end = 0.0;
    if (bc.isVelocity()) {
        end = bcValue(bc, clock.currentTime(), clock);
    } else {
        mid = bcValue(bc, clock.halfTime(), clock);
        end = useDrive(node) ? bcValue(bc,clock.currentTime(),clock) : node.dof(comp);
    }
    return bc.fullVel(mid, end, node.dofVelHalf(comp), clock.usedDt());
}

// ---------------- 增量状态与能量核算 ----------------

void FemModle::saveIncrState() {
    // 受约束节点没有独立求解槽，但承受的压力和阻尼仍对真实运动做功。
    const auto count = dofManager_.numDofs();
    const auto extra = adapt_ ? 6*adapt_->hangingNodes().size() : 0;
    dofStart_.resize(count+extra);
    std::size_t k=count;
    if (adapt_) {
        for (const auto& row : adapt_->hangingNodes()) {
            const Node* n=findNode(row.nodeId);
            for (int i=0;i<6;++i)
                dofStart_[k++]={n->disp(i),n->vel(i),n->dofExtForce(i),n->dofDampForce(i)};
        }
    }
    for (std::size_t i = 0; i < count; ++i) {
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        const Node& node = *dof.node;
        const int comp = dof.component;
        dofStart_[i] = {node.dof(comp), node.dofVel(comp), node.dofExtForce(comp),
                        node.dofDampForce(comp)};
    }
}

ModelEnergy FemModle::checkEnergy() {
    const std::size_t size = dofManager_.numDofs();
    const auto extra = adapt_ ? 6*adapt_->hangingNodes().size() : 0;
    if (size == 0 || dofStart_.size() != size+extra) {
        throw std::runtime_error("energy check requires an increment start state");
    }

    const bool firstIncr = !stepEnergy_.current;
    // initKE 记录分析步开始时的动能，用于能量核算。
    double initKE = 0.0;
    Vector vel(size);
    double extWork = 0.0;
    double dampWork = 0.0;
    bool bcWork = false;
    for (std::size_t i = 0; i < size; ++i) {
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        const Node& node = *dof.node;
        const int comp = dof.component;
        const DofStart& old = dofStart_[i];
        if (firstIncr) {
            initKE += 0.5 * node.dofMass(comp) * old.vel * old.vel;
        }
        const double delta = node.dof(comp) - old.disp;
        vel[i] = node.dofVel(comp);
        extWork += 0.5 * (old.ext + node.dofExtForce(comp)) * delta;
        dampWork += 0.5 * (old.damp + node.dofDampForce(comp)) * delta;
        bcWork = bcWork || (delta != 0.0 && nodeBC(i));
    }
    if (adapt_) {
        std::size_t k=size;
        for (const auto& row : adapt_->hangingNodes()) {
            const Node* n=findNode(row.nodeId);
            for (int i=0;i<6;++i) {
                const auto& old=dofStart_[k++];
                const double du=n->disp(i)-old.disp;
                if (firstIncr) initKE+=.5*n->dofMass(i)*old.vel*old.vel;
                extWork+=.5*(old.ext+n->dofExtForce(i))*du;
                dampWork+=.5*(old.damp+n->dofDampForce(i))*du;
            }
        }
    }
    if (firstIncr) {
        if (!std::isfinite(initKE)) throw std::runtime_error("non-finite initial kinetic energy");
        stepEnergy_ = {ModelEnergy{initKE, std::nullopt, 0.0, 0.0, {}},
                       initKE, std::nullopt, false};
    }
    const ModelEnergy energy = calcEnergy(vel, extWork, dampWork, bcWork);
    setEnergy(energy, bcWork);
    dofStart_.clear();
    return energy;
}

std::vector<const BoundaryCondition*> FemModle::nodeBCs(const Step& step) const {
    // 每次绑定从最近一次 OP=NEW 开始，后续定义仅覆盖目标节点的相应分量。
    if (!dofManager_.ready()) throw std::runtime_error("boundary binding requires a DOF layout");
    std::vector<const BoundaryCondition*> bcs(dofManager_.numDofs());
    const auto bind = [&](const std::vector<std::unique_ptr<BoundaryCondition>>& conditions,
                          const Step* scope) {
        for (const std::unique_ptr<BoundaryCondition>& bc : conditions) {
            const bool temp = step.heat().explicitTD && bc->firstDof()==11 && bc->lastDof()==11;
            if (temp && bc->isVelocity()) throw std::runtime_error("invalid velocity BC on temperature");
            if (!temp && (bc->firstDof() < 1 || bc->lastDof() > Node::kNDof || bc->firstDof() > bc->lastDof()))
                throw std::runtime_error("unsupported boundary on '" + bc->target() + "'");
            bool assigned = false;
            bool active = false;
            const auto targets = resolveNodeTarget(bc->target(), scope);
            for (const Node* node : targets) {
                if (!node->meshActive()) continue;
                if (!temp && node->rigid() && !node->rigidRef())
                    throw std::invalid_argument("apply mechanical boundaries at the rigid reference node");
                active = true;
                for (int dof = bc->firstDof(); dof <= bc->lastDof(); ++dof) {
                    const int eq = node->solveDof(Node::dofIndexFromAbaqusNumber(dof));
                    if (eq < 1) continue;
                    bcs[static_cast<std::size_t>(eq - 1)] = bc.get();
                    assigned = true;
                }
            }
            if (!assigned && (active || targets.empty()))
                throw std::runtime_error("boundary target has no active DOF: '" + bc->target() + "'");
        }
    };
    const auto pos = std::find(steps_.begin(), steps_.end(), &step);
    if (pos == steps_.end()) {
        // 独立构造的分析步没有模型内的前序步。
        if (!step.resetBC()) bind(boundaryConditions(), nullptr);
        bind(step.boundaryConditions(), &step);
    } else {
        auto first = pos;
        while (first != steps_.begin() && !(*first)->resetBC()) --first;
        if (!(*first)->resetBC()) bind(boundaryConditions(), nullptr);
        for (auto it = first; it != pos + 1; ++it)
            bind((*it)->boundaryConditions(), *it);
    }
    // 只为外边中点延续同一条边界条件。原始测点集合、集中力不扩展。
    if (adapt_) {
        for (const Node* n : nodes_) {
            const auto& ends = n->origin().endIds;
            if (!n->meshActive() || !ends[0]) continue;
            bool outer = false;
            for (const auto* e : n->elements()) {
                if (!e->meshActive()) continue;
                for (int i=0;i<4;++i) {
                    if (e->node(i)!=n && e->node((i+1)%4)!=n) continue;
                    if (!e->edgeNeighbors().at(2*i).elementId) outer=true;
                }
            }
            if (!outer) continue;
            for (int c=0;c<6;++c) {
                const int a=findNode(ends[0])->solveDof(c);
                const int b=findNode(ends[1])->solveDof(c);
                const int dst=n->solveDof(c);
                if (a>0 && b>0 && dst>0 && bcs[a-1]==bcs[b-1] && !bcs[dst-1])
                    bcs[dst-1]=bcs[a-1];
            }
        }
    }
    return bcs;
}

double FemModle::bcValue(const BoundaryCondition& bc, double time, const TimeControl& clock) {
    if (!std::isfinite(bc.value())) throw std::runtime_error("non-finite boundary magnitude");
    if (bc.amplitudeName().empty()) return bc.value();
    const Amplitude* amp = findAmplitude(bc.amplitudeName());
    if (!amp) throw std::runtime_error("unknown amplitude '" + bc.amplitudeName() + "'");
    if (amp->timeMode() == Amplitude::TimeMode::TotalTime) time += clock.stepStart();
    else {
        const auto held = heldTime_.find(&bc);
        if (held != heldTime_.end()) {
            // 显式温度边界进入后续步时不重放步时间幅值，恢复输入基值。
            // 总时间幅值在上方按连续的分析时间计算。
            if (bc.firstDof()==11 && bc.lastDof()==11) return bc.value();
            time = held->second;
        }
    }
    const double value = amp->evaluate(time);
    if (amp->valueMode() == Amplitude::ValueMode::Absolute) return value;
    return bc.value() * value;
}

void FemModle::initModelState(const Step& step) {
    bindContact(step);
    if (step.heat().explicitTD) bindFilms(step);
    stepBCs_.clear();
    bcStep_ = nullptr;
    const TimeControl* clock = step.timeControl();
    if (!clock || clock->currentTime() != 0.0) {
        throw std::runtime_error("initial boundary conditions require a clock at the start of the step");
    }
    std::vector<const BoundaryCondition*> bcs = nodeBCs(step);
    heldTime_.clear();
    for (const Step* prev : steps_) {
        if (prev == &step) break;
        for (const auto& bc : prev->boundaryConditions())
            if (!bc->amplitudeName().empty()) heldTime_.emplace(bc.get(), prev->timePeriod());
    }
    std::vector<double> vel(bcs.size());
    for (std::size_t i = 0; i < vel.size(); ++i) {
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        if (step.heat().explicitTD && dof.component==Node::kDofTemperature) continue;
        if (dof.component >= Node::kNDof)
            throw std::runtime_error("explicit mechanics received a non-mechanical DOF");
        const double disp = dof.node->dof(dof.component);
        vel[i] = dof.node->dofVel(dof.component);
        if (const BoundaryCondition* bc = bcs[i]) {
            const double prescribed = bcValue(*bc, clock->currentTime(), *clock);
            if (bc->isVelocity()) {
                vel[i] = prescribed;
            } else if (dof.node->rigidRef() || step.heat().explicitTD) {
                // 继承的 TOTAL TIME 幅值继续运行，STEP TIME 幅值保持不动。
                const auto rate = driveRate(*bc,0.,0.,*clock);
                if (rate) vel[i] = *rate;
            } else {
                const double scale = std::max({1.0, std::abs(disp), std::abs(prescribed)});
                if (!std::isfinite(prescribed) ||
                    std::abs(prescribed - disp) > 16.0 * std::numeric_limits<double>::epsilon() * scale)
                    throw std::runtime_error("discontinuous prescribed displacement at global DOF " +
                                             std::to_string(i + 1));
                if (bc->amplitudeName().empty()) vel[i] = 0.0;
            }
        }
        if (!std::isfinite(disp) || !std::isfinite(vel[i]))
            throw std::runtime_error("non-finite initial nodal displacement or velocity");
    }
    for (std::size_t i = 0; i < vel.size(); ++i) {
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        dof.node->setDofVel(dof.component, vel[i]);
        dof.node->setDofVelHalf(dof.component, vel[i]);
    }
    stepBCs_ = std::move(bcs);
    bcStep_ = &step;
    if (step.heat().explicitTD && clock->stepStart()>0.) {
        for (const auto& body : bodies_) body->syncSpeed();
    }
    if (adapt_) {
        adapt_->motion(*this,false);
        adapt_->motion(*this,true);
    }
    stepEnergy_ = {};
    dofStart_.clear();
}

const BoundaryCondition* FemModle::nodeBC(std::size_t index) const noexcept {
    if (!dofManager_.ready() || index >= stepBCs_.size()) {
        return nullptr;
    }
    return stepBCs_[index];
}

double FemModle::calcKinetic(const std::vector<double>* vel) const {
    double energy = 0.0;
    if (vel && vel->size() != dofManager_.numDofs())
        throw std::runtime_error("velocity size does not match the DOF layout");
    for (std::size_t i = 0; i < dofManager_.numDofs(); ++i) {
        const DofManager::NodeDof& dof = *dofManager_.activeDof(static_cast<int>(i + 1));
        double v = dof.node->dofVel(dof.component);
        if (vel) v = (*vel)[i];
        energy += 0.5 * dof.node->dofMass(dof.component) * v * v;
    }
    if (adapt_) {
        for (const auto& row : adapt_->hangingNodes()) {
            const auto* n = findNode(row.nodeId);
            for (int i=0; i<6; ++i) energy += .5*n->dofMass(i)*n->vel(i)*n->vel(i);
        }
    }
    for (const auto& body : bodies_) energy += body->kinetic(vel);
    if (!std::isfinite(energy)) throw std::runtime_error("non-finite kinetic energy");
    return energy;
}

ModelEnergy FemModle::calcEnergy(const std::vector<double>& vel, double extWork,
                                double dampWork, bool bcWork) const {
    const ModelEnergy& old = stepEnergy_.current.value();
    // 当前单元尚未汇总材料内能，内能项保留为未知。
    ModelEnergy next{calcKinetic(&vel), std::nullopt, old.externalWork + extWork,
                    old.dampingWork + dampWork, {}};
    if (!std::isfinite(next.externalWork) || !std::isfinite(next.dampingWork))
        throw std::runtime_error("non-finite work increment");
    // 给定运动的反力功尚未记入能量平衡。
    if (!stepEnergy_.hasBCWork && !bcWork && next.internal && stepEnergy_.startInternal) {
        next.balanceError = (next.kinetic - stepEnergy_.startKinetic) +
                            (*next.internal - *stepEnergy_.startInternal) -
                            next.externalWork + next.dampingWork;
        if (!std::isfinite(*next.balanceError)) throw std::runtime_error("non-finite energy balance");
    }
    return next;
}

void FemModle::setEnergy(const ModelEnergy& energy, bool bcWork) noexcept {
    stepEnergy_.current = energy;
    stepEnergy_.hasBCWork = stepEnergy_.hasBCWork || bcWork;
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
    if (it == amplitudeByName_.end()) return nullptr;
    return it->second;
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
    const Instance* instance = nullptr;
    const Node* scoped = nullptr;
    if (part) instance = part->instance();
    if (modelScope) {
        scoped = modelNodeByInputId(inputId);
    } else {
        scoped = part->findDeclaredNodeByInputId(inputId);
    }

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

    std::unique_ptr<Node> node = std::make_unique<Node>(id, inputId, x, y, z);
    Node* n = node.get();
    n->active_ = true; // 原始计算节点属于初始网格，自由度仍由 DofManager 判定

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
    lastNode_ = std::max(lastNode_, id);

    return n;
}

Node* FemModle::addAdaptiveNode(Part& part, int localId, const std::array<double, 3>& coords,
                               const Node::DofMask& dofs) {
    if (part.model() != this || !part.instance())
        throw std::invalid_argument("adaptive node requires a calculation instance Part");
    if (part.findDeclaredNodeByInputId(localId))
        throw std::invalid_argument("adaptive node label already exists in this Part");

    const int last = dofManager_.lastId_;
    const auto avail = static_cast<std::size_t>(std::numeric_limits<int>::max() - last);
    if (dofs.count() > avail)
        throw std::overflow_error("stable DOF ID exceeds int capacity");

    const int id = allocateNodeId();
    Node* node = addNode(id, coords[0], coords[1], coords[2], localId, &part);
    node->active_ = false; // 候选节点在新拓扑提交时才激活
    // 节点创建时只登记稳定编号。求解槽由后续的活动布局决定。
    for (std::size_t comp = 0; comp < Node::kMaxDof; ++comp) {
        if (dofs.test(comp)) node->globalDofs_[comp] = ++dofManager_.lastId_;
    }
    return node;
}

Node* FemModle::findNode(int id) {
    const auto it = globalToLocalId_.find(id);
    if (it == globalToLocalId_.end() || it->second < 0 ||
        it->second >= static_cast<int>(nodes_.size())) return nullptr;
    return nodes_[static_cast<size_t>(it->second)];
}

int FemModle::allocateNodeId() {
    // 在历史最大编号之后追加，已保留的休眠或预留编号不复用。
    if (lastNode_ == std::numeric_limits<int>::max())
        throw std::overflow_error("model node ID exceeds int capacity");
    return ++lastNode_;
}

void FemModle::recordInputNodeReference(int modelId, int inputId, const std::string& scope) {
    if (!findNode(modelId)) {
        std::string label = std::to_string(inputId);
        if (!scope.empty()) label = scope + "." + label;
        missingInputNodeLabels_.insert_or_assign(modelId, std::move(label));
    }
}

const Node* FemModle::findNode(int id) const {
    const auto it = globalToLocalId_.find(id);
    if (it == globalToLocalId_.end() || it->second < 0 ||
        it->second >= static_cast<int>(nodes_.size())) return nullptr;
    return nodes_[static_cast<size_t>(it->second)];
}

int FemModle::globalIdOf(int localId) const {
    if (localId < 0 || static_cast<std::size_t>(localId) >= nodes_.size()) return -1;
    return nodes_[static_cast<std::size_t>(localId)]->getId();
}

std::vector<int> FemModle::localToGlobalIds() const {
    std::vector<int> ids;
    ids.reserve(nodes_.size());
    for (const Node* node : nodes_) ids.push_back(node->getId());
    return ids;
}

int FemModle::localIdOf(int globalId) const {
    const auto it = globalToLocalId_.find(globalId);
    if (it == globalToLocalId_.end()) return -1;
    return it->second;
}

// ---------------- 单元 ----------------
void FemModle::registerElement(Element& elem, const Part& part, std::size_t localIndex) {
    elementLocations_.push_back({&part, localIndex});
    try {
        elementPtrs_.push_back(&elem);
    } catch (...) {
        elementLocations_.pop_back();
        throw;
    }
    elem.globalElementId_ = elementLocations_.size();
    dofManager_.clear();
}

std::optional<FemModle::ElementLocation> FemModle::elementLocation(std::size_t globalId) const {
    if (globalId == 0 || globalId > elementLocations_.size()) return std::nullopt;
    return elementLocations_[globalId - 1];
}

Element* FemModle::lookupElem(std::size_t globalId) const {
    // 注册表负责将全局号转换为计算 Part 和局部槽位，休眠不改变归属。
    const auto loc = elementLocation(globalId);
    if (!loc || !loc->part)
        throw std::out_of_range("unregistered element " + std::to_string(globalId));
    Element* elem = loc->part->elements().at(loc->localIndex);
    if (!elem || elem->globalElementId() != globalId || elem->part() != loc->part)
        throw std::logic_error("stale element location " + std::to_string(globalId));
    return elem;
}

Element& FemModle::elemById(std::size_t globalId) {
    return *lookupElem(globalId);
}

const Element& FemModle::elemById(std::size_t globalId) const {
    return *lookupElem(globalId);
}

std::optional<FemModle::PartAddr> FemModle::nodeAddr(int globalId) const {
    const Node* node = findNode(globalId);
    if (!node || !node->owningPart_) return std::nullopt;

    // 用内存归属定位实例。跨实例连接器可以引用节点，但不会改变其归属。
    const Instance* inst = node->owningPart_->instance();
    if (!inst) return std::nullopt;
    return PartAddr{inst, node->externalId()};
}

std::optional<FemModle::PartAddr> FemModle::elemAddr(std::size_t globalId) const {
    const auto loc = elementLocation(globalId);
    if (!loc) return std::nullopt;

    const Instance* inst = loc->part->instance();
    if (!inst) return std::nullopt;
    const Element* elem = loc->part->elements()[loc->localIndex];
    return PartAddr{inst, elem->getId()};
}

std::optional<int> FemModle::nodeId(const Instance& instance, int localId) const {
    if (instance.assembly() != &assembly()) return std::nullopt;
    const Node* node = instance.findNode(localId);
    if (!node) return std::nullopt;
    return node->getId();
}

std::optional<std::size_t> FemModle::elemId(const Instance& instance, int localId) const {
    if (instance.assembly() != &assembly()) return std::nullopt;
    const Element* elem = instance.findElement(localId);
    if (!elem || elem->globalElementId() == 0) return std::nullopt;
    return elem->globalElementId();
}

void FemModle::replaceElement(Element& previous, Element& replacement) {
    const std::size_t globalId = previous.globalElementId();
    const auto slot = std::find(elementPtrs_.begin(), elementPtrs_.end(), &previous);
    if (slot == elementPtrs_.end() || lookupElem(globalId) != &previous)
        throw std::logic_error("Element missing from model registry");
    // 重复 INP 标签替换原槽位，保留全局编号和计算 Part 下标。
    replacement.globalElementId_ = globalId;
    dofManager_.clear();
    // 新连接不再包含旧端点，局部质量更新无法自行找回它们。
    massReady_ = false;
    *slot = &replacement;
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
    if (Part* existing = findPart(name)) return *existing;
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
    const std::string key = Abaqus_Reader::labelKey(name);
    for (const std::unique_ptr<Part>& p : partStore_) if (Abaqus_Reader::labelKey(p->name()) == key) return p.get();
    return assembly().findPart(name);
}
Instance& FemModle::createInstance(const std::string& name, const std::string& sourcePartName) {
    std::string meshName = name;
    if (!sourcePartName.empty()) meshName = sourcePartName + "@" + name;
    while (findPart(meshName)) meshName += '_';
    std::unique_ptr<Part> mesh = std::make_unique<Part>(std::move(meshName));
    mesh->setModel(this);
    if (parts_.size() == parts_.capacity()) parts_.reserve(parts_.size() * 2 + 1);
    dofManager_.clear();
    Instance& instance = assembly().registerInstance(name, std::move(mesh));
    parts_.push_back(instance.part());
    if (!sourcePartName.empty()) instance.setSourcePartName(sourcePartName);
    return instance;
}
Part* FemModle::findInstancePart(const std::string& instanceName, const std::string& sourcePartName) const {
    const Instance* instance = assembly().findInstance(instanceName);
    if (!instance || Abaqus_Reader::labelKey(instance->sourcePartName()) !=
                         Abaqus_Reader::labelKey(sourcePartName)) {
        return nullptr;
    }
    return instance->part();
}
const Node* FemModle::findInstanceNode(const std::string& instance, const std::string& part, int id) const {
    const Part* mesh = findInstancePart(instance, part);
    if (!mesh) return nullptr;
    return mesh->findDeclaredNodeByInputId(id);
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
    if (found == modelNodesByInputId_.end()) return nullptr;
    return found->second;
}

const Part* FemModle::setMemberPart(const Set& set, const Set::Member& member) const {
    if (member.instance) return member.instance->part();
    if (member.meshScope == Set::MeshScope::Assembly) return assembly().geometryPart();
    if (member.meshScope == Set::MeshScope::Model) return modelGeometryPart_;
    switch (set.scope()) {
        case Set::Scope::Instance: {
            const Instance* instance = static_cast<const Instance*>(set.owner());
            if (!instance) return nullptr;
            return instance->part();
        }
        case Set::Scope::Part: return static_cast<const Part*>(set.owner());
        case Set::Scope::Assembly: return assembly().geometryPart();
        case Set::Scope::Step:
            if (assembly().name().empty() && assembly().instances().empty()) {
                return modelGeometryPart_;
            }
            return assembly().geometryPart();
        case Set::Scope::Model: return modelGeometryPart_;
    }
    return nullptr;
}

void FemModle::validateElementSet(const ElementSet& set) const {
    set.requireResolved();
    for (const Set::Member& member : set.members()) {
        const Part* part = setMemberPart(set, member);
        if (!part || part->model() != this || !part->findElement(member.id)) {
            std::string label = std::to_string(member.id);
            if (member.instance) label = member.instance->name() + "." + label;
            throw std::runtime_error("ELSET '" + set.name() + "' in '" + set.ownerName() +
                                     "' references missing INP element " + label);
        }
    }
}

bool FemModle::elementSetContains(const ElementSet& set, const Element& element) const {
    const Part* part = element.part();
    if (!part || part->model() != this) return false;
    const int id = element.getId();
    if (part->instance() && set.contains(id, part->instance())) return true;
    for (const Set::MeshScope scope : {Set::MeshScope::Owner, Set::MeshScope::Model, Set::MeshScope::Assembly}) {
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
    for (const Set::Member& member : set.members()) {
        const Part* part = setMemberPart(set, member);
        const bool modelScope = !member.instance && (member.meshScope == Set::MeshScope::Model ||
            (member.meshScope == Set::MeshScope::Owner &&
             (set.scope() == Set::Scope::Model || (set.scope() == Set::Scope::Step &&
              assembly().name().empty() && assembly().instances().empty()))));
        const Node* node = nullptr;
        if (modelScope) {
            node = modelNodeByInputId(member.id);
        } else if (part) {
            node = part->findDeclaredNodeByInputId(member.id);
        }
        if (!node || findNode(node->getId()) != node) {
            std::string label = std::to_string(member.id);
            if (member.instance) label = member.instance->name() + "." + label;
            throw std::runtime_error("NSET '" + set.name() + "' in '" + set.ownerName() +
                                     "': missing INP node " + label);
        }
        if (visited.insert(node).second) result.push_back(node);
    }
    return result;
}

std::vector<const Node*> FemModle::resolveNodeTarget(const std::string& target, const Step* step) const {
    std::string label = Abaqus_Reader::trim(target);
    const bool asmScope = Abaqus_Reader::stripQualifier(label, assembly().name());
    const std::size_t separator = Abaqus_Reader::labelSeparator(label);
    const Instance* instance = nullptr;
    if (separator != std::string::npos) {
        instance = assembly().findInstance(label.substr(0, separator));
    }
    if (instance) label.erase(0, separator + 1);

    int id = 0;
    const char* first = label.data();
    if (!label.empty() && label.front() == '+') ++first;
    const char* last = label.data() + label.size();
    const std::from_chars_result parsed = std::from_chars(first, last, id);
    if (parsed.ec == std::errc{} && parsed.ptr == last) {
        const Part* geometry = assembly().geometryPart();
        const bool assembled = asmScope || !assembly().name().empty() || !assembly().instances().empty();
        const Node* node = nullptr;
        if (instance) {
            node = instance->findNode(id);
        } else if (!assembled) {
            node = modelNodeByInputId(id);
        } else if (geometry) {
            node = geometry->findDeclaredNodeByInputId(id);
        }
        if (node) return {node};
    } else if (instance) {
        if (const NodeSet* set = instance->findNodeSet(label)) return resolveNodeSet(*set);
    } else {
        if (!asmScope && step) {
            if (const NodeSet* set = step->sets().findNodeSet(label)) return resolveNodeSet(*set);
        }
        if (const NodeSet* set = assembly().sets().findNodeSet(label)) return resolveNodeSet(*set);
        if (!asmScope) {
            if (const NodeSet* set = sets_.findNodeSet(label)) return resolveNodeSet(*set);
        }
    }
    throw std::runtime_error("Unknown INP node or NSET target '" + target + "'");
}

// ELSET 保留原始标签。到达活动叶即停止，粗化后不能再遍历休眠后代。
static void activeLeaves(const FemModle& model, const Element* el,
                         std::unordered_set<const Element*>& seen,
                         std::vector<const Element*>& out) {
    if (!seen.insert(el).second) return;
    if (el->meshActive()) {
        out.push_back(el);
        return;
    }
    for (auto id : el->childIds()) {
        if (!id) continue;
        const auto* child = &model.elemById(id);
        if (child->parentId()!=el->globalElementId() || child->part()!=el->part())
            throw std::logic_error("broken adaptive tree");
        activeLeaves(model,child,seen,out);
    }
}

std::vector<const Element*> FemModle::resolveElementTarget(const std::string& target, const Step* scope,
                                                           const Instance* instance) const {
    std::string label = Abaqus_Reader::trim(target);
    const bool qualified = Abaqus_Reader::stripQualifier(label, assembly().name());
    const std::size_t sep = Abaqus_Reader::labelSeparator(label);
    if (sep != std::string::npos) {
        if (const Instance* named = assembly().findInstance(label.substr(0, sep))) {
            instance = named;
            label.erase(0, sep + 1);
        }
    }

    int id = 0;
    if (Abaqus_Reader::parseInt(label, id)) {
        const bool assembled = qualified || !assembly().name().empty() || !assembly().instances().empty();
        const Part* part = modelGeometryPart_;
        if (instance) {
            part = instance->part();
        } else if (assembled) {
            part = assembly().geometryPart();
        }
        if (part) {
            if (const Element* element = part->findElement(id)) {
                std::vector<const Element*> result;
                std::unordered_set<const Element*> seen;
                activeLeaves(*this,element,seen,result);
                return result;
            }
        }
    } else {
        const ElementSet* set = nullptr;
        if (instance) {
            set = instance->findElementSet(label);
        } else {
            if (!qualified && scope) set = scope->sets().findElementSet(label);
            if (!set) set = assembly().sets().findElementSet(label);
            if (!set && !qualified) set = sets_.findElementSet(label);
        }
        if (set) {
            validateElementSet(*set);
            if (set->empty()) throw std::runtime_error("empty element target '" + target + "'");
            std::vector<const Element*> result;
            result.reserve(set->size());
            std::unordered_set<const Element*> seen;
            for (const Set::Member& member : set->members()) {
                const Element* element = setMemberPart(*set, member)->findElement(member.id);
                activeLeaves(*this,element,seen,result);
            }
            return result;
        }
    }
    throw std::runtime_error("unknown element or ELSET '" + target + "'");
}

std::vector<FemModle::LoadFace> FemModle::loadFaces(const std::string& target, const Step* scope) const {
    std::string label = Abaqus_Reader::trim(target);
    Abaqus_Reader::stripQualifier(label, assembly().name());
    const std::size_t sep = Abaqus_Reader::labelSeparator(label);
    const Instance* instance = nullptr;
    if (sep != std::string::npos) instance = assembly().findInstance(label.substr(0, sep));
    if (instance) label.erase(0, sep + 1);

    const std::string key = Abaqus_Reader::labelKey(label);
    const auto step = std::find(steps_.begin(), steps_.end(), scope);
    int index = -1;
    if (step != steps_.end()) index = static_cast<int>(step - steps_.begin());
    const Surface* surface = nullptr;
    for (const std::unique_ptr<InteractionObject>& inter : interactions_) {
        const Surface* candidate = dynamic_cast<const Surface*>(inter.get());
        if (!candidate || candidate->stepIndex() > index ||
            Abaqus_Reader::labelKey(candidate->name()) != key) continue;
        bool matches = false;
        if (instance) {
            matches = candidate->instance() == instance ||
                (!candidate->instance() && !candidate->partName().empty() &&
                 Abaqus_Reader::labelKey(candidate->partName()) ==
                     Abaqus_Reader::labelKey(instance->sourcePartName()));
        } else {
            matches = !candidate->instance() && candidate->partName().empty();
        }
        if (matches && (!surface || candidate->stepIndex() > surface->stepIndex() ||
            (candidate->stepIndex() == surface->stepIndex() && candidate->instance() && !surface->instance()))) {
            surface = candidate;
        }
    }
    if (!surface) throw std::runtime_error("unknown element surface '" + target + "'");
    if (Abaqus_Reader::toUpper(surface->type()) != "ELEMENT")
        throw std::runtime_error("expected an element-based surface: '" + target + "'");

    std::vector<LoadFace> faces;
    std::map<const Element*, std::unordered_set<std::string>> seen;
    const Step* faceScope = nullptr;
    if (surface->stepIndex() >= 0) faceScope = steps_[surface->stepIndex()];
    for (const std::string& line : surface->data()) {
        const std::vector<std::string> row = Abaqus_Reader::splitComma(line);
        if (row.size() < 2 || row[0].empty() || row[1].empty())
            throw std::runtime_error("surface requires explicit element faces: '" + target + "'");
        const std::string face = Abaqus_Reader::toUpper(row[1]);
        for (const Element* elem : resolveElementTarget(row[0], faceScope, instance)) {
            if (seen[elem].insert(face).second) faces.push_back({elem, face});
        }
    }
    if (faces.empty()) throw std::runtime_error("empty element surface '" + target + "'");
    return faces;
}

// ---------------- 材料 / 截面 ----------------
Material& FemModle::addMaterial(std::unique_ptr<Material> mat) {
    Material& ref = *mat;
    const std::string key = Abaqus_Reader::labelKey(ref.name());
    const auto existing = materials_.find(key);
    if (existing == materials_.end()) {
        materials_.emplace(key, std::move(mat));
        return ref;
    }

    const Material* previous = existing->second.get();
    std::vector<Element*> affected;
    for (Element* element : elementPtrs_) {
        const Section* section = element->section();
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
    for (const std::unique_ptr<Section>& section : assembly().sectionDeclarations()) rebind(*section);
    for (const Part* part : parts_) {
        for (const std::unique_ptr<Section>& section : part->sectionStore_) rebind(*section);
        for (const auto& entry : part->resolvedSections_) rebind(*entry.second);
    }
    for (const std::unique_ptr<Part>& part : partStore_)
        if (part->isDefinition())
            for (const std::unique_ptr<Section>& section : part->sectionStore_) rebind(*section);
    existing->second = std::move(mat);
    for (Element* element : affected) initializeElementState(*element);
    return ref;
}
Material* FemModle::findMaterial(const std::string& name) {
    auto it = materials_.find(Abaqus_Reader::labelKey(name));
    if (it == materials_.end()) return nullptr;
    return it->second.get();
}
Section& FemModle::addSection(std::unique_ptr<Section> sec) {
    return assembly().addSectionDeclaration(std::move(sec));
}

std::vector<const Section*> FemModle::sections() const {
    std::vector<const Section*> result;
    for (const Part* part : parts_) {
        const std::vector<const Section*> local = part->sections();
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
    if (it == orientationByName_.end()) return nullptr;
    return it->second;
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
    // 全量重绑没有旧、新连接清单，需重新建立质量基准。
    massReady_ = false;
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
        part->edgeReady_ = false;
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
    for (Instance* instance : assembly().instances())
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
    const auto bindMat = [&](Section& section) {
        if (!section.materialName().empty()) section.setMaterial(findMaterial(section.materialName()));
    };
    for (const std::unique_ptr<Section>& section : assembly().sectionDeclarations()) bindMat(*section);
    for (Part* part : parts_) {
        part->resolvedSections_.clear();
        for (const std::unique_ptr<Section>& section : part->sectionStore_) bindMat(*section);
    }

    std::unordered_set<const ElementSet*> seenSets;
    const auto includes = [&](const ElementSet* set, const Element& element) {
        if (!set) return false;
        if (seenSets.insert(set).second) validateElementSet(*set);
        return elementSetContains(*set, element);
    };
    const auto matchSec = [&](const Element& element, const Section& section) {
        const Part* part = element.part();
        const Instance* owner = part->instance();
        std::string name = section.elsetName();
        const Instance* instance = section.instanceScope();
        if (section.assemblyScoped() && !instance) Abaqus_Reader::stripQualifier(name, assembly().name());
        const std::size_t separator = Abaqus_Reader::labelSeparator(name);
        if (!instance && section.assemblyScoped() && separator != std::string::npos)
            instance = assembly().findInstance(name.substr(0, separator));
        if (instance) {
            if (instance != owner || instance->assembly() != &assembly()) return false;
            std::string label = name;
            if (!section.instanceScope()) label = name.substr(separator + 1);
            return includes(instance->findElementSet(label), element);
        }
        if (section.assemblyScoped()) {
            return includes(assembly().sets().findElementSet(name), element);
        }
        const Part* scope = section.part();
        if (scope && scope != part) return false;
        const ElementSet* set = nullptr;
        if (scope) {
            set = scope->findElementSet(name);
        } else {
            set = findElementSet(name);
        }
        // 兼容模型级截面直接引用 Part 集合的既有 INP 文件。
        if (!set && !scope) set = part->findElementSet(name);
        return includes(set, element);
    };

    // 完成截面匹配和集合校验后再写回单元，避免失败时留下部分绑定。
    std::vector<const Section*> assigned;
    assigned.reserve(elementPtrs_.size());
    for (Element* elem : elementPtrs_) {
        Part* part = elem->part();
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
                if (candidate <= priority || !matchSec(*elem, *section)) continue;
                resolved = section.get();
                priority = candidate;
            }
        };
        consider(part->sectionStore_);
        consider(assembly().sectionDeclarations());

        // NODAL THICKNESS 只需对启用该选项的壳截面及其壳单元进行检查。
        const ShellElement* shellElem = dynamic_cast<const ShellElement*>(elem);
        if (resolved && resolved->usesNodalThickness() && shellElem) {
            if (!shellElem->topologyBound())
                throw std::runtime_error(
                    "NODAL THICKNESS section assigned to an unbound shell element");

            for (const Node* node : shellElem->nodes()) {
                if (!node->nodalThickness())
                    throw std::runtime_error(
                        "NODAL THICKNESS missing at INP node " +
                        std::to_string(node->externalId()) + " for element " +
                        std::to_string(elem->getId()) + " in Part '" + part->name() + "'");
            }
        }
        assigned.push_back(resolved);
    }

    int nResolved = 0;
    // 第二阶段：应用第一阶段确定的截面，并初始化每个单元的积分点状态。
    // assignments 与 elementPtrs_ 按相同下标一一对应。
    for (std::size_t i = 0; i < elementPtrs_.size(); ++i) {
        Element* elem = elementPtrs_[i];
        const Section* resolved = assigned[i];
        if (resolved) {
            Part* part = elem->part();
            // 单元所属的计算 Part 已持有该 Section 时直接复用；
            // 否则在该计算 Part 创建本地副本，确保单元引用的 Section 生命周期安全。
            const Section* partSec = nullptr;
            if (resolved->part() == part) {
                partSec = resolved;
            } else {
                partSec = &part->resolveSection(*resolved);
            }
            elem->setSection(partSec);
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
    const auto writeWrap = [&os](const std::string& label,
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
    std::size_t asmNodes = 0;
    for (const Node* n : nodes_)
        if (n && (!n->part() || n->part() == assembly().geometryPart())) ++asmNodes;
    if (dofManager_.ready()) {
        os << "[DOFs before constraints] " << dofManager_.numDofs()
           << "  temperature=" << heatSlots_.size() << "\n";
        if (!heatSlots_.empty()) {
            double low = std::numeric_limits<double>::infinity();
            double high = -low;
            for (const auto& slot : heatSlots_) {
                const double temp = findNode(slot.nodeId)->dof(Node::kDofTemperature);
                low = std::min(low,temp);
                high = std::max(high,temp);
            }
            os << "[Initial temperature range] " << low << " .. " << high << "\n";
        }
        for (const auto& item : initTemp_)
            os << "   initial temperature " << item.first << " = " << item.second << "\n";
    }
    if (hasHeatStep())
        os << "[Thermal] Conducting rigid bodies: " << bodies_.size()
           << ". Frictional heating, surface film and variable mass scaling available.\n";
    os << "[Assembly Nodes] " << asmNodes;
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
        writeWrap("   element types", typeItems);
    }
    {
        int dimCount[4] = {0, 0, 0, 0};
        std::vector<int> catCount(Element::categoryCount(), 0);
        for (const Element* e : elementPtrs_) {
            const int d = e->dimension();
            if (d >= 1 && d <= 3) ++dimCount[d];
            const std::size_t category = static_cast<std::size_t>(e->category());
            if (category < catCount.size()) ++catCount[category];
        }
        os << "   dimension types:";
        for (int d = 1; d <= 3; ++d) os << "  " << d << "D=" << dimCount[d];
        os << "\n   categories:\n";
        const std::size_t structural = static_cast<std::size_t>(Element::Category::Structural);
        const std::size_t shell = static_cast<std::size_t>(Element::Category::Shell);
        const std::size_t beam = static_cast<std::size_t>(Element::Category::Beam);
        const std::size_t cohesive = static_cast<std::size_t>(Element::Category::Cohesive);
        const std::size_t connector = static_cast<std::size_t>(Element::Category::Connector);
        const std::size_t mass = static_cast<std::size_t>(Element::Category::Mass);
        const std::size_t rotInertia = static_cast<std::size_t>(Element::Category::RotaryInertia);
        const std::size_t spring = static_cast<std::size_t>(Element::Category::Spring);
        const std::size_t rigid = static_cast<std::size_t>(Element::Category::Rigid);
        const std::size_t gasket = static_cast<std::size_t>(Element::Category::Gasket);
        std::size_t rodCount = 0;
        for (const Element* element : elementPtrs_) {
            if (element && !element->type().empty() && element->type()[0] == 'T') ++rodCount;
        }
        os << "     - Structural: " << (catCount[structural] + catCount[shell] + catCount[beam]) << "\n"
           << "         - Shell: " << catCount[shell] << "\n"
           << "         - Beam: " << catCount[beam] << "\n"
           << "         - Rod/Truss: " << rodCount << "\n";
        os << "     - Special Purpose: " << (catCount[cohesive] + catCount[connector] +
                                              catCount[mass] + catCount[rotInertia] +
                                              catCount[spring] + catCount[rigid] + catCount[gasket]) << "\n"
           << "         - Cohesive: " << catCount[cohesive] << "\n"
           << "         - Connector: " << catCount[connector] << "\n"
           << "         - Mass: " << catCount[mass] << "\n"
           << "         - Rotary Inertia: " << catCount[rotInertia] << "\n"
           << "         - Spring: " << catCount[spring] << "\n"
           << "         - Rigid: " << catCount[rigid] << "\n"
           << "         - Gasket: " << catCount[gasket] << "\n";
        for (std::size_t i = 0; i < Element::categoryCount(); ++i) {
            const Element::Category category = static_cast<Element::Category>(i);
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
        // 同一类型可以使用不同截面，分别统计基础规则点数和已分配的材料积分点数。
        {
            std::map<std::tuple<std::string, int, std::size_t, bool>, int> byScheme;
            for (const Element* e : elementPtrs_)
                ++byScheme[std::make_tuple(e->type(), e->numGaussPoints(),
                                           e->materialPointCount(),
                                           e->reducedIntegration())];
            os << "   integration schemes (type / rule points / material points / reduced):\n";
            for (const auto& kv : byScheme) {
                const char* scheme = " [full]";
                if (std::get<3>(kv.first)) scheme = " [REDUCED]";
                os << "     - " << std::get<0>(kv.first)
                   << ": " << std::get<1>(kv.first) << " rule points, "
                   << std::get<2>(kv.first) << " material points"
                   << scheme
                   << "  x" << kv.second << "\n";
            }
        }
        // 逐单元信息暂时关闭，保留上面的统计。调试拓扑时可恢复。
        // if (elementPtrs_.size() <= 32)
        //     for (const Element* e : elementPtrs_)
        //         os << "   - elem " << e->getId() << " [" << e->type() << "] "
        //            << e->dimensionLabel() << " geometry=" << e->geometryShapeName() << "\n";
    }
    {
        size_t links = 0, orphans = 0, unbound = 0;
        for (const Node* n : nodes_) { links += n->elements().size(); if (n->elements().empty()) ++orphans; }
        for (const Element* e : elementPtrs_) if (!e->topologyBound()) ++unbound;
        os << "[Topology]   node->element links: " << links
           << ", nodes w/o element: " << orphans << ", unbound elements: " << unbound << "\n";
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
        const auto& h = m->heat();
        if (!h.cp.empty() || !h.cond.empty() || !h.elastic.empty() || !h.rho.empty())
            os << "     table rows: density=" << h.rho.size() << " elastic=" << h.elastic.size()
               << " conductivity=" << h.cond.size() << " specific heat=" << h.cp.size()
               << " expansion=" << h.alpha.size() << "\n";
        if (h.hardJC) {
            os << "     Johnson-Cook A B n m Tm Tref:";
            for (double v : *h.hardJC) os << ' ' << v;
            os << "  heat fraction=" << h.inelasticHeatFraction.value_or(0.);
            if (h.rateJC) os << "  C=" << (*h.rateJC)[0] << " rate0=" << (*h.rateJC)[1];
            os << "\n";
        }
        if (const ElasticMaterial* em = dynamic_cast<const ElasticMaterial*>(m))
            os << "     E = " << em->young() << ", nu = " << em->poisson() << "\n";
        if (const FluidMaterial* fm = dynamic_cast<const FluidMaterial*>(m)) {
            os << "     EOS = " << fm->equationOfStateType()
               << " (" << fm->equationOfStateValues().size() << " values)\n";
            os << "     viscosity = " << fm->viscosityDefinition()
               << " (" << fm->viscosityValues().size() << " values)\n";
        }
    }
    const std::vector<const Section*> modelSecs = sections();
    os << "[Sections]   " << modelSecs.size() << "\n";
    for (const Section* s : modelSecs) {
        os << "   - " << s->kind() << "  elset='" << s->elsetName() << "'";
        if (!s->materialName().empty()) os << "  material=" << s->materialName();
        const auto* solid = dynamic_cast<const SolidSection*>(s);
        if (solid && !solid->control().empty()) os << "  controls=" << solid->control();
        os << "\n";
    }
    os << "[Data Blocks] " << dataBlocks_.size() << "\n";
    for (const std::unique_ptr<AbaqusDataBlock>& block : dataBlocks_)
        if (block) os << "   - *" << block->kind() << " ("
                     << block->data().size() << " data lines)\n";
    os << "[Filters] " << outputFilters_.size() << "\n";
    for (const std::unique_ptr<OutputFilter>& filter : outputFilters_)
        if (filter) os << "   - " << filter->name() << " ["
                       << filter->type() << "] " << filter->summary() << "\n";
    os << "[Mass Scaling] " << massScalings_.size() << "\n";
    for (const std::unique_ptr<MassScaling>& scaling : massScalings_)
        if (scaling) os << "   - " << (scaling->variable() ? "" : "FIXED MASS SCALING  ") << scaling->summary() << "\n";
    os << "[Interactions] " << interactions_.size() << "\n";
    for (const std::unique_ptr<InteractionObject>& inter : interactions_) {
        if (!inter) continue;
        const char* scope = " (model data)";
        if (inter->stepIndex() >= 0) scope = " (step data)";
        os << "   - " << inter->keyword() << "  [" << inter->category() << "]  "
           << inter->summary() << scope;
        if (!inter->name().empty()) os << " " << inter->name();
        if (inter->keyword()=="CONTACT PAIR")
            for (const auto& row : inter->data()) os << "  " << row;
        os << "\n";
    }
    os << "[BCs]        " << bcs_.size() << "\n";
    for (const std::unique_ptr<BoundaryCondition>& bc : bcs_)
        os << "   - " << bc->kind() << " on '" << bc->target() << "' dof "
           << bc->firstDof() << "-" << bc->lastDof() << " = " << bc->value() << "\n";
    os << "[Loads]      " << loads_.size() << "\n";
    for (const std::unique_ptr<Load>& ld : loads_) os << "   - " << ld->kind() << " on '" << ld->target() << "'\n";
    os << "[Parts]      " << parts_.size() << "\n";
    for (const Part* p : parts_) {
        if (!p) continue;
        os << "   - " << p->name() << " (" << p->nodes().size() << " nodes, "
           << p->elements().size() << " elems";
        if (p->model() == this) os << ", owner ok";
        os << ")\n";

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
        writeWrap("       element types", typeItems, 6, 9);

        std::map<int, int> byDim;
        std::size_t nBound = 0;
        for (const Element* e : p->elements()) {
            if (!e) continue;
            ++byDim[e->dimension()];
            if (e->section()) ++nBound;
        }
        os << "       dimensions:";
        if (byDim.empty()) os << " (none)";
        for (const auto& kv : byDim) os << "  " << kv.first << "D=" << kv.second;
        os << "\n";
        os << "       elements with section: " << nBound << "/"
           << p->elements().size() << "\n";

        // 截面：Abaqus 允许 *SECTION 家族写在 *PART 内部，读取时挂到该零件
        const std::vector<const Section*> partSecs = p->sections();
        os << "       sections: " << partSecs.size();
        if (partSecs.empty()) os << "  (none)";
        os << "\n";
        for (const Section* sec : partSecs) {
            if (!sec) continue;
            os << "         - " << sec->kind() << "  elset='" << sec->elsetName() << "'";
            if (!sec->materialName().empty()) os << "  material=" << sec->materialName();
            os << "\n";
        }

        // 集合名（Abaqus 的集合名是零件局部的，这里按零件分开展示）
        writeWrap("       node sets", p->nodeSetNames(), 6, 9);
        writeWrap("       element sets", p->elementSetNames(), 6, 9);
    }
    std::string asmName = assembly().name();
    if (asmName.empty()) asmName = "(unnamed)";
    os << "[Assembly]   " << asmName
       << ", " << assembly().instances().size() << " instance(s)\n";
    for (const Instance* inst : assembly().instances()) {
        if (!inst) continue;
        os << "   - " << inst->name() << " -> part '"
           << inst->sourcePartName() << "'";
        if (inst->part() && inst->part()->name() != inst->sourcePartName())
            os << ", mesh '" << inst->part()->name() << "'";
        os << "\n";
        if (inst->hasTranslation()) {
            const std::array<double, 3>& t = inst->translation();
            os << "       translation: (" << t[0] << ", " << t[1]
               << ", " << t[2] << ")\n";
        }
        if (inst->hasRotation()) {
            const std::array<double, 3>& point = inst->rotationPoint();
            const std::array<double, 3>& axis = inst->rotationAxis();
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
    for (const std::unique_ptr<Amplitude>& a : amplitudeStore_)
        os << "   - " << a->name() << " (" << a->definition() << ")\n";
    os << "[Steps]      " << steps_.size() << "\n";
    for (const Step* st : steps_) {
        os << "   - '" << st->name() << "'\n";
        os << "       type: " << st->typeName() << "\n";
        const auto& heat = st->heat();
        if (heat.explicitTD) {
            os << "       " << st->analysisKeyword() << ", EXPLICIT  fixed dt=" << heat.fixedDt << "\n";
            for (const auto& req : st->outputRequests()) {
                os << "       output " << req.mode;
                for (const auto& opt : req.options)
                    if (!opt.second.empty()) os << " " << opt.first << "=" << opt.second;
                os << "\n";
            }
            for (const auto& film : heat.films)
                os << "       SFILM " << film.surface << " sink=" << film.sink << " h=" << film.coeff << "\n";
        }
        if (heat.explicitTD || st->type() == Step::Type::ExplicitDynamic)
            os << "       period: " << st->timePeriod() << "\n";
        const char* nlgeom = "NO";
        if (st->nlgeom()) nlgeom = "YES";
        os << "       nlgeom: " << nlgeom << "\n"
           << "       boundary conditions: " << st->boundaryConditions().size() << "\n"
           << "       loads: " << st->loads().size() << "\n"
           << "       mass scaling: " << st->massScalings().size() << "\n";
        for (const std::unique_ptr<BoundaryCondition>& bc : st->boundaryConditions())
            os << "       bc:  " << bc->kind() << " on '" << bc->target() << "' dof "
               << bc->firstDof() << "-" << bc->lastDof() << " = " << bc->value() << "\n";
        for (const std::unique_ptr<Load>& ld : st->loads())
            os << "       ld:  " << ld->kind() << " on '" << ld->target() << "'\n";
        if (st->bulkViscosity())
            os << "       bulk viscosity: linear=" << st->bulkViscosity()->linear()
               << ", quadratic=" << st->bulkViscosity()->quadratic() << "\n";
    }
    os << "================================================\n";
}

} // namespace DGFEM


