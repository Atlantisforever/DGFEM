#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS4.h"
#include "EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.h"
#include "EngineModle/FEMModel/section/ShellSection.h"
#include "EngineModle/FEMModel/section/SolidSection.h"
#include "Reader/Abaqus_Reader.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string_view>

#if defined(_MSC_VER) && defined(_DEBUG)
#include <crtdbg.h>
#endif

namespace {
using namespace DGFEM;
namespace fs = std::filesystem;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

class CaptureDiagnostics {
public:
    CaptureDiagnostics() : original_(std::cerr.rdbuf(buffer_.rdbuf())) {}
    ~CaptureDiagnostics() { std::cerr.rdbuf(original_); }
    std::string text() const { return buffer_.str(); }

private:
    std::ostringstream buffer_;
    std::streambuf* original_;
};

std::string load(FemModle& model, const fs::path& path) {
    CaptureDiagnostics diag;
    require(model.loadFromInp(path.string()), "INP did not load");
    return diag.text();
}

void requireUnnumbered(const FemModle& model) {
    for (const Node* node : model.nodes())
        require(node->activeDofs().none() &&
                std::all_of(node->globalDofs().begin(), node->globalDofs().end(),
                            [](int dof) { return dof == -1; }),
                "phase A activated or numbered a degree of freedom");
}

const Element& element(const Part& part, int id) {
    const auto* found = part.findElement(id);
    require(found != nullptr, "element label missing from its Part");
    return *found;
}

const char* materialName(const Element& element) {
    require(element.section() && element.section()->material(), "material section not bound");
    return element.section()->material()->name().c_str();
}

void requireTopology(const Element& element, const Part& part) {
    require(element.part() == &part && element.topologyBound(), "Part/Element link missing");
    for (const Node* node : element.nodes()) {
        require(node->part() == &part && node->isConnectedTo(&element), "reverse node link missing");
        require(std::count(part.nodes().begin(), part.nodes().end(), node) == 1,
                "node missing or duplicated in Part");
    }
}

std::string writeVtk(FemModle& model, const fs::path& build, const std::string& name) {
    const auto directory = build / "stage_a_output";
    const auto filename = name + ".vtk";
    model.output().setOutputDir(directory.string());
    require(model.output().writeInitialMesh(model, filename), "VTK output failed");
    std::ifstream file(directory / filename);
    require(file.is_open(), "VTK output could not be reopened");
    return {std::istreambuf_iterator<char>{file}, std::istreambuf_iterator<char>{}};
}

void readerScope(const fs::path& path) {
    FemModle raw;
    Abaqus_Reader reader;
    require(reader.read(path.string(), raw), "raw reader failed");
    const Part* part = raw.findPart("ONE");
    require(part && part->nodes().empty() && part->declaredNodes().size() == 6,
            "raw reader did not keep declarations separate from topology");
    require(part->isDefinition() && part->findDeclaredNodeByInputId(101)->x() == 0.,
            "placing the first instance modified its Part definition");
    require(part->declaredNodes().front()->part() == nullptr &&
            !element(*part, 7).topologyBound() && !element(*part, 7).section(),
            "raw reader bound topology or a section too early");
    requireUnnumbered(raw);

    FemModle model;
    load(model, path);
    const Part* one = model.findInstancePart("ONE-1", "ONE");
    const Part* two = model.findInstancePart("TWO-1", "TWO");
    require(one && two && !model.findPart("ONE") && !model.findPart("TWO") && !model.findPart("ORPHAN"),
            "source Parts were retained or contributed assembly nodes");
    const auto* geometry = model.assembly().geometryPart();
    require(geometry && geometry->numNodes() == 1 && model.numParts() == 3 && model.numNodes() == 11,
            "direct Assembly node was lost or the model registry counted template nodes");
    const auto modelIds = model.localToGlobalIds();
    require(modelIds.size() == model.nodes().size() &&
            model.globalIdOf(-1) == -1 && model.globalIdOf(model.numNodes()) == -1,
            "node index snapshot has the wrong bounds");
    for (std::size_t index = 0; index < modelIds.size(); ++index) {
        const int local = static_cast<int>(index);
        require(modelIds[index] == model.nodes()[index]->getId() &&
                model.globalIdOf(local) == modelIds[index] && model.localIdOf(modelIds[index]) == local,
                "model node ID and array index did not round-trip");
    }
    const auto& first = element(*one, 7);
    const auto& second = element(*two, 7);
    requireTopology(first, *one);
    requireTopology(second, *two);
    require(first.node(0)->externalId() == second.node(0)->externalId() &&
            first.nodeId(0) != second.nodeId(0), "Part node namespaces collided");
    require(std::string_view(materialName(first)) == "MAT1" &&
            std::string_view(materialName(second)) == "MAT2", "same-name Part ELSET crossed scope");
    const auto* orphan = one->findDeclaredNodeByInputId(105);
    require(orphan && orphan->part() == one && orphan->elements().empty(),
            "declared instance orphan node lost");
    const auto* generated = one->findNodeSet("MADE");
    require(generated && generated->ids() == std::vector<int>{104, 105, 106} &&
            model.resolveNodeSet(*generated)[1] == orphan, "NGEN set lost its endpoint labels");
    requireUnnumbered(model);
}

void rejectUnboundDofs(FemModle& model) {
    bool rejected = false;
    try {
        model.run();
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).find("unbound node topology") != std::string_view::npos;
    }
    require(rejected && !model.dofManager().ready(), "unbound element accepted for numbering");
    requireUnnumbered(model);
}

void invalidConnectivity(const fs::path& path, const fs::path& build, const std::string& name) {
    FemModle model;
    const auto diag = load(model, path);
    const auto message = name == "incomplete_nodes" ? "requires 8 node(s), got 7" :
                                                    "missing INP node P.999 (model node ";
    require(diag.find(message) != std::string::npos, "expected input diagnosis missing");
    const auto* part = model.findPart("P");
    require(part && model.numElements() == 1, "invalid element was discarded");
    const auto& invalid = element(*part, 200);
    require(!invalid.topologyBound() && invalid.nodes().empty(), "partial connectivity was bound");
    for (const Node* node : model.nodes())
        require(node->elements().empty(), "unbound element left reverse node links");
    require(writeVtk(model, build, name).find("CELLS 0 0") != std::string::npos,
            "unbound element reached VTK output");
    rejectUnboundDofs(model);
}

void continuation(const fs::path& path, const fs::path& build) {
    FemModle model;
    load(model, path);
    const auto* part = model.findPart("P");
    require(part && model.numElements() == 2 && model.numNodes() == 20,
            "two and three line records did not produce exactly two elements");
    for (int id : {200, 201}) {
        const auto& continued = element(*part, id);
        requireTopology(continued, *part);
        require(continued.numNodes() == 20, "C3D20 connectivity count is wrong");
        for (int i = 0; i < 20; ++i)
            require(continued.node(i)->externalId() == i + 1, "continued node order is wrong");
    }
    require(writeVtk(model, build, "continuation").find("CELLS 2 42") != std::string::npos,
            "continued connectivity did not reach the writer");
}

void instances(const fs::path& path) {
    FemModle model;
    load(model, path);
    const auto& assembly = model.assembly();
    const auto* a = assembly.findInstance("A");
    const auto* b = assembly.findInstance("B");
    const auto* c = assembly.findInstance("C");
    require(model.numNodes() == 15 && model.numElements() == 7,
            "instance meshes are missing or duplicated in the model");
    require(a && b && c && b->part() != a->part() && c->part() != b->part() &&
            c->part() != a->part(), "instances do not own separate meshes");
    require(a->assembly() == &assembly && b->assembly() == &assembly,
            "instances lost their Assembly backlink");
    require(a->sourcePartName() == "BODY" && b->sourcePartName() == "BODY" && c->sourcePartName() == "BODY" &&
            model.findInstancePart("B", "BODY") == b->part() &&
            !model.findInstancePart("B", "WRONG") && !model.findPart("BODY"),
            "instances lost their source Part");
    const auto& first = element(*a->part(), 7);
    const auto& second = element(*b->part(), 7);
    const auto& third = element(*c->part(), 7);
    for (std::size_t i = 0; i < model.elements().size(); ++i) {
        const Element* elem = model.elements()[i];
        const auto loc = model.elementLocation(elem->globalElementId());
        require(elem->globalElementId() == i + 1 && loc && loc->part == elem->part() &&
                loc->localIndex < loc->part->elements().size() &&
                loc->part->elements()[loc->localIndex] == elem,
                "global element ID did not resolve to its Part slot");
    }
    require(first.globalElementId() != second.globalElementId() &&
            first.globalElementId() != third.globalElementId() &&
            second.globalElementId() != third.globalElementId() &&
            !model.elementLocation(0) && !model.elementLocation(model.elements().size() + 1),
            "global element IDs collided or accepted an invalid ID");
    requireTopology(first, *a->part());
    requireTopology(second, *b->part());
    requireTopology(third, *c->part());
    require(a->findElement(7) == &first && b->findElement(7) == &second &&
            a->findNode(101) == first.node(0) && b->findNode(101) == second.node(0) &&
            a->findNodeSet("PIN")->contains(101) && b->findNodeSet("PIN")->contains(101) &&
            model.resolveNodeSet(*a->findNodeSet("PRE_PIN")) == std::vector<const Node*>{first.node(0)} &&
            model.findInstanceNode("B", "BODY", 101) == second.node(0) &&
            c->findElementSet("BASE")->contains(7), "instance-qualified lookup is inconsistent");
    require(first.nodeId(0) != second.nodeId(0) && second.nodeId(0) != third.nodeId(0) &&
            third.nodeId(0) != first.nodeId(0), "instance model node IDs collided");
    for (const Instance* inst : {a, b, c}) {
        const auto nodeId = model.nodeId(*inst, 101);
        const auto elemId = model.elemId(*inst, 7);
        require(nodeId && elemId && *nodeId == inst->findNode(101)->getId() &&
                *elemId == inst->findElement(7)->globalElementId(),
                "instance-local labels did not resolve to the correct global IDs");
        const auto nodeAddr = model.nodeAddr(*nodeId);
        const auto elemAddr = model.elemAddr(*elemId);
        require(nodeAddr && nodeAddr->instance == inst && nodeAddr->localId == 101 &&
                elemAddr && elemAddr->instance == inst && elemAddr->localId == 7,
                "global IDs did not round-trip to the correct instance and label");
    }
    FemModle foreign;
    require(!foreign.nodeId(*a, 101) && !foreign.elemId(*a, 7) &&
            !model.nodeId(*a, -1) && !model.elemId(*a, -1) &&
            !model.nodeAddr(-1) && !model.elemAddr(0),
            "instance address lookup accepted an invalid ID or a foreign instance");
    for (const Element* elem : model.elements()) {
        if (!elem->part()->instance())
            require(!model.elemAddr(elem->globalElementId()),
                    "an Assembly-owned element incorrectly resolved to an instance");
    }
    require(first.node(0)->x() == 10. && second.node(0)->x() == 20. &&
            third.node(0)->x() == 0. && std::abs(second.node(1)->y() - 1.) < 1e-10,
            "instance placement leaked to another mesh or rotation was not applied");
    require(first.node(0)->inputCoordinates() == std::array<double, 3>{0., 0., 0.} &&
            second.node(1)->inputCoordinates() == std::array<double, 3>{1., 0., 0.},
            "assembly transformation overwrote the original INP coordinates");
    model.assembly().findInstance("B")->applyPlacement();
    require(std::abs(second.node(1)->x() - 20.) < 1e-10 &&
            std::abs(second.node(1)->y() - 1.) < 1e-10,
            "applying placement twice moved the assembled nodes");
    require(std::string_view(materialName(first)) == "ORIGINAL" &&
            std::string_view(materialName(second)) == "OVERRIDE" &&
            std::string_view(materialName(third)) == "ORIGINAL" &&
            std::string_view(materialName(element(*b->part(), 8))) == "ASM_MAT",
            "instance/Assembly section overrides have the wrong scope");
    require(first.numIntegrationPoints() == 4 && second.numIntegrationPoints() == 4 &&
            first.integrationPoint(0) != first.integrationPoint(1) &&
            first.integrationPoint(0) != second.integrationPoint(0), "integration state is shared");
    require(first.section() != third.section() && first.section()->part() == a->part() &&
            third.section()->part() == c->part() && first.section()->material() == third.section()->material(),
            "instances must own separate sections while sharing model material");
    const auto* overSec = element(*b->part(), 8).section();
    require(overSec && overSec->part() == b->part(),
            "Assembly section did not produce a Part-owned copy");
    const auto* pins = assembly.sets().findNodeSet("PINS");
    const auto* cells = assembly.sets().findElementSet("CELLS");
    require(pins && pins->ids() == std::vector<int>{101} && pins->size() == 3 &&
            pins->contains(101, a) && pins->contains(101, b) && pins->contains(101, c) &&
            model.resolveNodeSet(*pins) == std::vector<const Node*>{first.node(0), second.node(0), third.node(0)},
            "inherited instance node set lost input labels or instance identities");
    require(cells && cells->size() == 6 && cells->ids().size() == 2 &&
            cells->contains(7, a) && cells->contains(7, b) && cells->contains(7, c),
            "inherited element set lost an instance or changed INP labels");
    const auto& link = element(*assembly.geometryPart(), 300);
    require(link.node(0) == first.node(0) && link.node(1) == second.node(0),
            "cross-instance element resolved the wrong endpoint");
    const auto* linkNodes = assembly.sets().findNodeSet("LINK_NODES");
    require(linkNodes && model.resolveNodeSet(*linkNodes) ==
            std::vector<const Node*>{first.node(0), second.node(0)},
            "NSET derived from a cross-instance ELSET lost endpoint namespaces");
    const auto* step = model.steps().front();
    require(step->assembly() == &assembly, "step lost its Assembly link");
    const auto* chosen = step->sets().findNodeSet("SELECTED");
    require(chosen && model.resolveNodeSet(*chosen) ==
            std::vector<const Node*>{second.node(0), c->findNode(199)} &&
            model.resolveNodeTarget(step->boundaryConditions().front()->target(), step) ==
            std::vector<const Node*>{second.node(0)} &&
            model.resolveNodeTarget("ASM.A.101", step) == std::vector<const Node*>{first.node(0)},
            "qualified NSET or boundary target resolved the wrong instance");
    const auto* missing = assembly.sets().findNodeSet("MISSING_MEMBER");
    require(missing && missing->contains(999, a), "unresolved INP label was discarded");
    bool rejected = false;
    try {
        model.resolveNodeSet(*missing);
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).find("A.999") != std::string_view::npos;
    }
    require(rejected, "missing set node was silently mapped to another namespace");
    bool partialErr = false;
    try {
        model.resolveNodeTarget("ASM.INHERITED_BAD");
    } catch (const std::runtime_error& error) {
        partialErr = std::string_view(error.what()).find("A.NO_SUCH_SET") != std::string_view::npos;
    }
    require(partialErr, "a malformed inherited set resolved to a partial boundary target");
    requireUnnumbered(model);
    model.run();
    require(model.dofManager().ready() && model.dofManager().numDofs() == 26 &&
            first.node(0)->globalDof(0) != second.node(0)->globalDof(0),
            "run did not prepare independent instance DOFs");
    require(first.node(0)->globalDofForInputComponent(1) == 1 &&
            first.node(0)->globalDofForInputComponent(0) == -1 &&
            !model.dofManager().nodeDof(0) && !model.dofManager().nodeDof(27),
            "global equation numbering is outside 1..n");
    for (int number = 1; number <= 26; ++number) {
        const auto* entry = model.dofManager().nodeDof(number);
        require(entry && entry->node->globalDof(entry->component) == number,
                "global equation reverse lookup did not round-trip");
    }
    for (int equation : model.dofManager().locationVector(link))
        require(equation >= 1 && equation <= 26, "location vector has a non-equation index");
    std::ostringstream dofSummary;
    model.dofManager().summary(model, dofSummary);
    const auto report = dofSummary.str();
    require(report.find("Instance 'A' (source Part 'BODY'): 9 DOFs on its nodes, 8 DOFs used by its elements") != std::string::npos &&
            report.find("Instance 'B' (source Part 'BODY'): 9 DOFs on its nodes, 8 DOFs used by its elements") != std::string::npos &&
            report.find("Instance 'C' (source Part 'BODY'): 8 DOFs on its nodes, 8 DOFs used by its elements") != std::string::npos &&
            report.find("Assembly 'ASM' direct geometry: 0 DOFs on its nodes, 6 DOFs used by its elements") != std::string::npos,
            "DOF diagnostics merged instances or counted externally referenced equations as owned");
    require(report.find("INP 101, Instance 'A' (source Part 'BODY')") != std::string::npos &&
            report.find("INP 101, Instance 'B' (source Part 'BODY')") != std::string::npos &&
            report.find("[referenced by another mesh]") != std::string::npos &&
            report.find("[no connected elements]") != std::string::npos,
            "DOF diagnostics lost instance node identities or mesh adjacency");
    model.finalizeElements();
    require(element(*b->part(), 8).section()->part() == b->part() &&
            b->part()->sections().size() == 3, "section rebuild lost or duplicated Part-owned sections");
    require(first.node(0)->numElements() == 3 && second.node(0)->numElements() == 3,
            "rebuilding topology duplicated or lost reverse links");
    require(!model.dofManager().ready() && first.node(0)->globalDof(0) == 1,
            "rebuilding topology did not preserve the stable DOF ID");
    for (const Node* node : model.nodes())
        require(node->activeDofs().none() && node->solveDof(0) == -1,
                "rebuilding topology retained stale activity or a solve slot");
    require(model.buildDofManager().numDofs() == 26, "DOF rebuild changed the numbering domain");

    Node* nodeC = c->findNode(101);
    const int id = nodeC->globalDof(0);
    for (Element* elem : c->part()->elements()) model.setMeshActive(*elem, false);
    for (Node* node : c->part()->nodes()) model.setMeshActive(*node, false);
    const auto& asleep = model.buildAdaptiveDofs();
    require(asleep.numDofs() == 18 && nodeC->globalDof(0) == id &&
            nodeC->solveDof(0) == -1 && !asleep.nodeDof(id),
            "adaptive DOF rebuild discarded a stable ID or included a dormant node");
    for (Node* node : c->part()->nodes()) model.setMeshActive(*node, true);
    for (Element* elem : c->part()->elements()) model.setMeshActive(*elem, true);
    const auto& awake = model.buildAdaptiveDofs();
    require(awake.numDofs() == 26 && nodeC->globalDof(0) == id && nodeC->solveDof(0) > 0 &&
            awake.nodeDof(id) && awake.nodeDof(id)->node == nodeC,
            "reactivation did not restore the original stable DOF ID");
}

void missingInstances(const fs::path& path) {
    FemModle model;
    const auto diag = load(model, path);
    require(model.numElements() == 2 && diag.find("INP node P-1.107") != std::string::npos &&
            diag.find("INP node P-2.107") != std::string::npos,
            "cloned missing references did not retain their input labels");
    for (const auto* element : model.elements())
        require(!element->topologyBound(), "cloning turned a missing reference into valid topology");
    rejectUnboundDofs(model);
}

void groundConnector(const fs::path& path, const fs::path& build) {
    FemModle model;
    load(model, path);
    const auto& part = *model.modelGeometryPart();
    require(model.numElements() == 3 &&
            element(part, 1).numNodes() == 1 && !element(part, 1).connectorGroundAtFirstEnd() &&
            element(part, 2).numNodes() == 1 && element(part, 2).connectorGroundAtFirstEnd() &&
            element(part, 3).numNodes() == 2, "ground endpoint was parsed as a continuation line");
    require(writeVtk(model, build, "ground_connector").find("CELL_TYPES 3\n1\n1\n3") !=
            std::string::npos, "grounded connectors did not produce vertex cells");
    model.run();
    require(model.dofManager().numDofs() == 9, "run did not number the three connector nodes");
}

void topologyRegression(const fs::path& path, const fs::path& build) {
    FemModle model;
    load(model, path);
    const auto* instance = model.assembly().findInstance("plate");
    require(instance && model.numElements() == 1 && model.findInstancePart("PLATE", "BODY") == instance->part(),
            "duplicate label or mixed-case topology lookup failed");
    const auto& repl = element(*instance->part(), 7);
    require(repl.node(3) == instance->findNode(105), "latest ELEMENT definition was not used");
    require(model.resolveNodeTarget("ASM.PLATE.endnodes").back() == instance->findNode(105),
            "NSET derived from ELSET used stale connectivity");
    const auto* step = model.steps().front();
    const auto bcNodes = model.resolveNodeTarget(step->boundaryConditions().front()->target(), step);
    require(bcNodes == std::vector<const Node*>{instance->findNode(105)} &&
            step->boundaryConditions().front()->assemblyName() == "Asm" &&
            model.resolveNodeTarget("asm.plate.\"Top.Edge, Left\"") == bcNodes,
            "legal mixed-case or quoted Abaqus label did not resolve");
    const auto vtk = writeVtk(model, build, "topology_regression");
    require(vtk.find("CELLS 1 5\n4 0 1 2 4\n") != std::string::npos,
            "VTK connectivity does not reflect the latest ELEMENT record");

    auto& material = model.addMaterial(std::make_unique<ElasticMaterial>("STEEL", 2000., 0.2));
    require(repl.section()->material() == &material && repl.numIntegrationPoints() == 4,
            "replacing a bound material left a stale section or discarded the new state");
    for (const auto* point : repl.integrationPoints())
        require(point->material() == &material && point->material()->young() == 2000.,
                "integration point retained the old material");
    model.run();

    FemModle invalid;
    load(invalid, path.parent_path() / "invalid_sets.inp");
    for (const auto& [target, reference] : {
             std::pair{"Derived", "MissingSet"}, std::pair{"BadRange", "1,4,2"}}) {
        bool rejected = false;
        try {
            invalid.resolveNodeTarget(target);
        } catch (const std::runtime_error& error) {
            rejected = std::string_view(error.what()).find(reference) != std::string_view::npos;
        }
        require(rejected, "malformed input resolved to a partial node set");
    }

    FemModle ownership;
    auto& a = ownership.createInstance("A", "P");
    auto& b = ownership.createInstance("B", "P");
    Node* aNode = ownership.addNode(1, 0., 0., 0., 101, a.part());
    bool aliasErr = false;
    try {
        b.part()->addNode(aNode);
    } catch (const std::invalid_argument&) {
        aliasErr = true;
    }
    require(aliasErr && !b.findNode(101), "instance accepted a node owned by another instance");
    auto* bNode = ownership.addNode(2, 0., 0., 0., 101, b.part());
    b.setTranslation(10., 0., 0.);
    auto& foreign = b.part()->addElement(createElementByType("MASS", 7, {aNode->getId()}));
    {
        CaptureDiagnostics diag;
        ownership.finalizeElements();
        require(diag.text().find("outside its instance") != std::string::npos,
                "cross-instance connectivity did not emit a diagnostic");
    }
    require(aNode->x() == 0. && bNode->x() == 10., "instance placement changed a foreign node");
    require(!foreign.topologyBound() && !aNode->isConnectedTo(&foreign),
            "an instance element bound to a node from another instance");

    Part source("ShellSource", true);
    auto composite = std::make_unique<ShellSection>("PLY", true);
    composite->setOffset(0.125);
    composite->addLayer(0.4, 3, "STEEL", 45., "Top");
    const auto& base = static_cast<const ShellSection&>(source.addSection(std::move(composite)));
    Part mesh("ShellInstance");
    mesh.inheritSectionsFrom(source);
    const auto* copy = dynamic_cast<const ShellSection*>(mesh.sections().front());
    require(copy && copy->part() == &mesh && copy->offset() == base.offset() &&
            copy->layers().front() != base.layers().front() &&
            copy->layers().front()->thickness == base.layers().front()->thickness &&
            copy->layers().front()->angle == 45., "composite section layers were not copied independently");
}

void assemblyVtk(const fs::path& path, const fs::path& build) {
    FemModle model;
    load(model, path);
    require(!model.findPart("P") && !model.findPart("UNUSED") &&
            model.numNodes() == 6 && model.numElements() == 4,
            "source definitions contributed to the model mesh");
    const auto* globalRoot = model.findNodeSet("SHARED_LABEL");
    require(globalRoot && model.resolveNodeSet(*globalRoot).front()->x() == -99. &&
            model.resolveNodeTarget("ASM.SHARED_LABEL").front()->x() == 99.,
            "same INP label collided between model and Assembly scopes");
    model.run();
    require(model.dofManager().numDofs() == 18,
            "instances lost the inherited connector section after source disposal");
    std::ostringstream dofSummary;
    model.dofManager().summary(model, dofSummary);
    const auto report = dofSummary.str();
    require(report.find("Model direct geometry: 3 DOFs on its nodes, 3 DOFs used by its elements") != std::string::npos &&
            report.find("Assembly 'ASM' direct geometry: 3 DOFs on its nodes, 3 DOFs used by its elements") != std::string::npos,
            "DOF diagnostics did not separate the two direct geometry scopes");
    const auto vtk = writeVtk(model, build, "assembly_vtk");
    require(vtk.find("POINTS 5 double\n11 0 0\n12 0 0\n21 0 0\n22 0 0\n99 0 0\n") != std::string::npos,
            "VTK did not export exactly the placed Assembly nodes");
    require(vtk.find("CELLS 3 8\n2 0 1\n2 2 3\n1 4\n") != std::string::npos,
            "VTK did not export Assembly connectivity in the assembled node namespace");

    model.createElementSet("ASSEMBLY_ONLY").add({900, nullptr, Set::MeshScope::Assembly});
    model.addSection(std::make_unique<SolidSection>("ASSEMBLY_ONLY", "", 1.));
    model.finalizeElements();
    require(!element(*model.modelGeometryPart(), 900).section() && element(*model.assembly().geometryPart(), 900).section(),
            "section was bound to the wrong element with an identical label");

    FemModle progModel;
    auto& instance = progModel.createInstance("I", "P");
    instance.setTranslation(3., 0., 0.);
    const double center[] = {3., 0., 0.};
    const double axis[] = {0., 0., 1.};
    instance.setRotation(center, axis, 90.);
    Node* node = progModel.addNode(1, 2., 0., 0., 101, instance.part());
    progModel.finalizeElements();
    require(instance.findNode(101) == node && std::abs(node->x() - 3.) < 1e-12 &&
            node->y() == 2. && node->part() == instance.part(),
            "finalizeElements did not place programmatically created instance geometry");
    require(progModel.addNode(1, 4., 0., 0., 101, instance.part()) == node,
            "updating an instance node changed its identity");
    const auto* added = progModel.addNode(2, 1., 2., 0., 102, instance.part());
    progModel.finalizeElements();
    require(node->inputCoordinates()[0] == 4. && std::abs(node->x() - 3.) < 1e-12 && node->y() == 4. &&
            added->inputCoordinates()[1] == 2. && std::abs(added->x() - 1.) < 1e-12 &&
            std::abs(added->y() - 1.) < 1e-12,
            "added or modified nodes lost their placement or original coordinates");

    FemModle plate;
    plate.buildDemoPlate(1, 1, 1., 1.);
    const auto& cell = element(*plate.parts().front(), 1);
    const auto detJ = cell.integrationPoint(0)->detJ();
    plate.addNode(4, 2., 1., 0.);
    require(cell.integrationPointsValid() && cell.integrationPoint(0)->detJ() > detJ,
            "node update did not refresh integration geometry");
}

void instanceValidation(const fs::path& fixtures) {
    FemModle model;
    const auto warnings = load(model, fixtures / "invalid_instances.inp");
    require(warnings.find("source *PART 'UNKNOWN' not found") != std::string::npos &&
            warnings.find("invalid placement value") != std::string::npos &&
            warnings.find("invalid rotation axis") != std::string::npos &&
            warnings.find("duplicate name") != std::string::npos,
            "invalid instances did not emit diagnostics");
    const auto& assembly = model.assembly();
    require(assembly.instances().size() == 2 && !assembly.geometryPart() &&
            model.numNodes() == 2 && model.numElements() == 2 && !model.findPart("P"),
            "invalid instance content polluted the Assembly mesh");
    const auto* a = model.findInstanceNode("A", "P", 101);
    const auto* b = model.findInstanceNode("B", "P", 101);
    require(a && a->x() == 11. && b && b->x() == 21.,
            "invalid instances interfered with valid instance placement");

    FemModle badSec;
    {
        CaptureDiagnostics diag;
        require(!badSec.loadFromInp((fixtures / "invalid_section.inp").string()) &&
                diag.text().find("ELSET 'BASE' in 'P@A' has unresolved INP reference 'UNDEFINED'") !=
                    std::string::npos && !element(*badSec.assembly().findInstance("A")->part(), 7).section(),
                "section was bound to an incomplete ELSET");
    }

    FemModle badConn;
    load(badConn, fixtures / "assembly_vtk.inp");
    badConn.assembly().findInstance("A")->part()->createElementSet("LINK").addUnresolvedReference("UNDEFINED");
    try {
        badConn.run();
        throw std::logic_error("connector DOFs were assigned using an incomplete ELSET");
    } catch (const std::runtime_error& error) {
        require(std::string_view(error.what()).find("ELSET 'LINK' in 'P@A' has unresolved INP reference 'UNDEFINED'") !=
                    std::string_view::npos, "wrong diagnostic for incomplete connector ELSET");
    }
    requireUnnumbered(badConn);

    FemModle noConn;
    load(noConn, fixtures / "assembly_vtk.inp");
    noConn.assembly().findInstance("A")->part()->createElementSet("LINK").add(999);
    try {
        noConn.run();
        throw std::logic_error("connector DOFs were assigned using an ELSET with a missing element");
    } catch (const std::runtime_error& error) {
        require(std::string_view(error.what()).find("references missing INP element 999") != std::string_view::npos,
                "missing connector label diagnostic did not name the missing element");
    }
    requireUnnumbered(noConn);

    FemModle noSec;
    load(noSec, fixtures / "instances.inp");
    noSec.assembly().findInstance("B")->part()->createElementSet("BASE").add(999);
    try {
        noSec.finalizeElements();
        throw std::logic_error("section was assigned using an ELSET with a missing element");
    } catch (const std::runtime_error& error) {
        require(std::string_view(error.what()).find("references missing INP element 999") != std::string_view::npos,
                "invalid section diagnostic did not name the missing element");
    }
    for (const auto* cell : noSec.elements())
        require(!cell->section() && cell->numIntegrationPoints() == 0,
                "failed section validation left a partially initialized model");

    for (const auto& [filename, expected] : {
             std::pair{"unclosed_instance.inp", "missing *END INSTANCE"},
             std::pair{"duplicate_assembly.inp", "multiple *ASSEMBLY blocks"},
             std::pair{"assembly_in_step.inp", "outside geometry blocks and analysis steps"}}) {
        FemModle badGeom;
        CaptureDiagnostics diag;
        require(!badGeom.loadFromInp((fixtures / filename).string()) &&
                diag.text().find(expected) != std::string::npos &&
                badGeom.numNodes() == 0 && badGeom.assembly().instances().empty(),
                "malformed geometry reached the model before block validation");
    }
}

void instanceMeshed(const fs::path& path, const fs::path& build) {
    FemModle model;
    load(model, path);
    const auto* mesh = model.findInstancePart("A", "BRICK");
    require(mesh && model.numNodes() == 8 && model.numElements() == 1,
            "mesh defined within the instance was not loaded");
    const auto& cell = element(*mesh, 7);
    requireTopology(cell, *mesh);
    require(cell.node(0)->x() == 10. && cell.node(0)->inputCoordinates()[0] == 0. &&
            std::string_view(materialName(cell)) == "MAT", "instance placement or section was lost");
    require(cell.numIntegrationPoints() == 8 && cell.integrationPointsValid(),
            "C3D8 integration points are missing or incorrectly owned");
    model.run();
    require(model.dofManager().numDofs() == 24, "C3D8 mechanical DOF count is incorrect");
    const auto vtk = writeVtk(model, build, "instance_meshed");
    require(vtk.find("CELLS 1 9\n8 0 1 2 3 4 5 6 7\n") != std::string::npos,
            "C3D8 VTK connectivity was truncated or reordered");
}

class FailingIntegrationElement : public CPS4 {
public:
    using CPS4::CPS4;

    void initializeIntegrationPoints(const Material& material) override {
        allocateIntegrationPoints(material);
        throw std::runtime_error("injected integration failure");
    }
};

class FailingPointFactory : public ElasticMaterial {
public:
    explicit FailingPointFactory(bool throwOnFailure)
        : ElasticMaterial("injected factory", 1000., 0.3), throwOnFailure_(throwOnFailure) {}

    std::unique_ptr<MaterialPointState> createPointState() const override {
        if (calls_++ == 0) return ElasticMaterial::createPointState();
        if (throwOnFailure_) throw std::runtime_error("injected material factory failure");
        return nullptr;
    }

private:
    const bool throwOnFailure_;
    mutable int calls_ = 0;
};

void requireFactoryRollback(bool throwOnFailure) {
    FailingPointFactory factory(throwOnFailure);
    CPS4 element(1, {1, 2, 3, 4});
    bool rejected = false;
    try {
        element.initializeIntegrationPoints(factory);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected && element.numIntegrationPoints() == 0,
            "partial material-point allocation was retained after factory failure");
}

void lifecycleIteration(const fs::path& fixtures) {
    instances(fixtures / "instances.inp");
    missingInstances(fixtures / "instance_missing.inp");

    FemModle model;
    model.buildDemoPlate(1, 1, 1., 1.);
    Part& part = *model.parts().front();
    const auto& original = element(part, 1);
    auto& failing = part.addElement(std::make_unique<FailingIntegrationElement>(2, original.nodeIds()));
    model.findElementSet("ALL")->add(2);
    CaptureDiagnostics diag;
    model.finalizeElements();
    require(diag.text().find("injected integration failure") != std::string::npos,
            "integration exception did not reach the recovery path");
    require(failing.topologyBound() && failing.numIntegrationPoints() == 0 &&
            original.numIntegrationPoints() == 4 && original.integrationPointsValid(),
            "failed integration initialization left partial state or affected another element");
    requireFactoryRollback(false);
    requireFactoryRollback(true);
}

void lifecycle(const fs::path& fixtures) {
    lifecycleIteration(fixtures);
#if defined(_MSC_VER) && defined(_DEBUG)
    _CrtMemState before{}, after{}, difference{};
    _CrtMemCheckpoint(&before);
#endif
    for (int i = 0; i < 32; ++i) lifecycleIteration(fixtures);
#if defined(_MSC_VER) && defined(_DEBUG)
    _CrtMemCheckpoint(&after);
    require(_CrtCheckMemory() != 0, "CRT debug heap integrity check failed");
    if (_CrtMemDifference(&difference, &before, &after)) {
        _CrtMemDumpStatistics(&difference);
        throw std::runtime_error("live CRT heap allocations changed after model destruction");
    }
    std::cout << "CRT debug heap: no change in live allocations across 32 model lifecycle iterations.\n";
#endif
}
} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 4, "expected a case, fixture directory and build directory");
        const std::string name = argv[1];
        const fs::path fixtures = argv[2];
        const fs::path build = argv[3];
        const fs::path input = fixtures / (name + ".inp");

        if (name == "reader_scope") readerScope(input);
        else if (name == "incomplete_nodes" || name == "missing_nodes") invalidConnectivity(input, build, name);
        else if (name == "continuation") continuation(input, build);
        else if (name == "instances") instances(input);
        else if (name == "instance_missing") missingInstances(input);
        else if (name == "ground_connector") groundConnector(input, build);
        else if (name == "assembly_vtk") assemblyVtk(input, build);
        else if (name == "instance_validation") instanceValidation(fixtures);
        else if (name == "instance_meshed") instanceMeshed(input, build);
        else if (name == "topology_regression") topologyRegression(input, build);
        else if (name == "lifecycle") lifecycle(fixtures);
        else throw std::runtime_error("unknown test case");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
