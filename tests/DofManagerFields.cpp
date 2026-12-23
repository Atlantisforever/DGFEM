#include "Core/Element.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/ShellElement.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/section/ShellSection.h"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace DGFEM;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

const Node& node(const FemModle& model, int id) {
    const Node* found = model.findNode(id);
    require(found != nullptr, "expected test node was not found");
    return *found;
}

const Element& element(const FemModle& model, int id) {
    const Element* found = model.findElement(id);
    require(found != nullptr, "expected test element was not found");
    return *found;
}

void addNodes(FemModle& model, Part& part, int firstId, int count) {
    for (int i = 0; i < count; ++i)
        model.addNode(firstId + i, static_cast<double>(i), 0.0, 0.0, std::nullopt, &part);
}

void addShellElement(FemModle& model, const std::string& type, const std::string& partName,
                    int elementId, int firstNodeId, int nodeCount, int sectionPoints,
                    const std::vector<int>& compositeLayerPoints = {}) {
    Part& part = model.createPart(partName);
    addNodes(model, part, firstNodeId, nodeCount);

    std::vector<int> nodeIds;
    nodeIds.reserve(static_cast<std::size_t>(nodeCount));
    for (int i = 0; i < nodeCount; ++i) nodeIds.push_back(firstNodeId + i);
    part.addElement(createElementByType(type, elementId, nodeIds));
    part.createElementSet("SHELLS").add(elementId);

    std::unique_ptr<ShellSection> section;
    if (compositeLayerPoints.empty()) {
        section = std::make_unique<ShellSection>("SHELLS", "MAT", 1.0);
        section->setIntegrationPointsThroughThickness(sectionPoints);
    } else {
        section = std::make_unique<ShellSection>("SHELLS", true);
        for (int points : compositeLayerPoints)
            section->addLayer(0.5, points, "MAT");
    }
    part.addSection(std::move(section));
}

class TestDofElement final : public Element {
public:
    TestDofElement(int id, const std::vector<int>& nodeIds, int component)
        : Element(id, "TEST_DOF", nodeIds, 0, Category::Unknown, -1, 0),
          component_(component) {}

    std::optional<ElementDofLayout> dofLayout() const override {
        ElementDofLayout result;
        result.entries.push_back({0, component_});
        return result;
    }

    void initializeIntegrationPoints(const Material&) override {}
    double characteristicLength(const double*) const override { return 1.0; }
    void ComputeMass() const override { rejectMass(); }

private:
    int component_;
};

void testAbaqusFieldDofNumbering() {
    FemModle model("FieldDOF");

    // 在同一模型中覆盖纯热、热力耦合、孔压和声学等自由度布局。
    Part& thPart = model.createPart("THERMAL");
    addNodes(model, thPart, 1, 4);
    thPart.addElement(createElementByType("DC2D4", 101, {1, 2, 3, 4}));

    Part& tmPart = model.createPart("THERMO_MECHANICAL");
    addNodes(model, tmPart, 5, 8);
    tmPart.addElement(createElementByType(
        "C3D8T", 102, {5, 6, 7, 8, 9, 10, 11, 12}));

    Part& porePart = model.createPart("PORE_PRESSURE");
    addNodes(model, porePart, 13, 8);
    porePart.addElement(createElementByType(
        "C3D8P", 103, {13, 14, 15, 16, 17, 18, 19, 20}));

    Part& acPart = model.createPart("ACOUSTIC");
    addNodes(model, acPart, 21, 2);
    acPart.addElement(createElementByType("AC1D2", 104, {21, 22}));

    Part& hiDofPart = model.createPart("HIGH_DOF");
    addNodes(model, hiDofPart, 23, 1);
    hiDofPart.addElement(std::make_unique<TestDofElement>(
        105, std::vector<int>{23}, Node::dofIndexFromAbaqusNumber(34)));

    Part& mixedPart = model.createPart("MIXED");
    addNodes(model, mixedPart, 24, 4);
    mixedPart.addElement(createElementByType("CPS4", 106, {24, 25, 26, 27}));
    mixedPart.addElement(createElementByType("DC2D4", 107, {24, 25, 26, 27}));

    Part& thLinePart = model.createPart("THERMAL_LINE");
    addNodes(model, thLinePart, 28, 2);
    thLinePart.addElement(createElementByType("DC1D2", 108, {28, 29}));

    Part& axiPart = model.createPart("AXISYMMETRIC_THERMO_MECHANICAL");
    addNodes(model, axiPart, 30, 4);
    axiPart.addElement(createElementByType("CAX4RT", 109, {30, 31, 32, 33}));

    Part& acSolPart = model.createPart("ACOUSTIC_SOLID");
    addNodes(model, acSolPart, 34, 8);
    acSolPart.addElement(createElementByType(
        "AC3D8", 110, {34, 35, 36, 37, 38, 39, 40, 41}));

    Part& infAcPart = model.createPart("ACOUSTIC_INFINITE");
    addNodes(model, infAcPart, 42, 8);
    infAcPart.addElement(createElementByType(
        "ACIN3D8", 111, {42, 43, 44, 45, 46, 47, 48, 49}));

    model.finalizeElements();
    const DofManager& dofs = model.buildDofManager();

    // 4 thermal + 8*(3 translation + temperature) + 8*(3 translation + pressure)
    // + 2 acoustic pressure + 1 DOF-34 + 4*(two translations + temperature)
    // + 2 thermal + 4*(two translations + temperature) + 8 + 8 acoustic pressure.
    require(dofs.numDofs() == 113, "unexpected global equation count for mixed-field DOFs");

    const Node& thNode = node(model, 1);
    require(thNode.globalDofForInputComponent(11) > 0 &&
            thNode.globalDofForInputComponent(1) == -1,
            "thermal element did not activate only temperature DOF 11");

    const Node& tmNode = node(model, 5);
    require(tmNode.globalDofForInputComponent(1) > 0 &&
            tmNode.globalDofForInputComponent(2) > 0 &&
            tmNode.globalDofForInputComponent(3) > 0 &&
            tmNode.globalDofForInputComponent(11) > 0 &&
            tmNode.globalDofForInputComponent(4) == -1,
            "thermo-mechanical element produced an incorrect nodal DOF set");

    const Node& poreNode = node(model, 13);
    require(poreNode.globalDofForInputComponent(8) > 0 &&
            poreNode.globalDofForInputComponent(11) == -1,
            "pore-pressure element did not activate DOF 8 correctly");

    const Node& acNode = node(model, 21);
    require(acNode.globalDofForInputComponent(8) > 0 &&
            acNode.globalDofForInputComponent(1) == -1,
            "acoustic element did not activate pressure DOF 8 correctly");

    const Node& hiDofNode = node(model, 23);
    require(hiDofNode.globalDofForInputComponent(34) > 0 &&
            hiDofNode.globalDofForInputComponent(35) == -1,
            "DofManager did not number the highest standard Abaqus DOF slot");

    const Node& sharedNode = node(model, 24);
    require(sharedNode.globalDofForInputComponent(1) > 0 &&
            sharedNode.globalDofForInputComponent(2) > 0 &&
            sharedNode.globalDofForInputComponent(11) > 0 &&
            sharedNode.globalDofForInputComponent(3) == -1,
            "shared-node activation did not form the union of element DOF layouts");

    const Node& thLineNode = node(model, 28);
    require(thLineNode.globalDofForInputComponent(11) > 0 &&
            thLineNode.globalDofForInputComponent(1) == -1,
            "DC1D2 did not activate temperature DOF 11");

    const Node& axiNode = node(model, 30);
    require(axiNode.globalDofForInputComponent(1) > 0 &&
            axiNode.globalDofForInputComponent(2) > 0 &&
            axiNode.globalDofForInputComponent(11) > 0 &&
            axiNode.globalDofForInputComponent(3) == -1,
            "CAX4RT did not activate its radial, axial, and temperature DOFs");

    const Node& acSolNode = node(model, 34);
    const Node& infAcNode = node(model, 42);
    require(acSolNode.globalDofForInputComponent(8) > 0 &&
            acSolNode.globalDofForInputComponent(1) == -1 &&
            infAcNode.globalDofForInputComponent(8) > 0 &&
            infAcNode.globalDofForInputComponent(1) == -1,
            "3D acoustic elements did not activate pressure DOF 8");

    require(dofs.locationVector(element(model, 101)).size() == 4 &&
            dofs.locationVector(element(model, 102)).size() == 32 &&
            dofs.locationVector(element(model, 103)).size() == 32 &&
            dofs.locationVector(element(model, 104)).size() == 2 &&
            dofs.locationVector(element(model, 105)).size() == 1 &&
            dofs.locationVector(element(model, 106)).size() == 8 &&
            dofs.locationVector(element(model, 107)).size() == 4 &&
            dofs.locationVector(element(model, 108)).size() == 2 &&
            dofs.locationVector(element(model, 109)).size() == 12 &&
            dofs.locationVector(element(model, 110)).size() == 8 &&
            dofs.locationVector(element(model, 111)).size() == 8,
            "mixed-field element location vectors have incorrect lengths");

    const auto nDofBefore = dofs.numDofs();
    const auto oldLoc = dofs.locationVector(element(model, 106));
    const auto& planeDofs = dofs.layout(element(model, 106)).entries;
    require(planeDofs.size() == 8 &&
            planeDofs[0].nodeIndex == 0 && planeDofs[0].component == Node::kDofUx &&
            planeDofs[1].nodeIndex == 0 && planeDofs[1].component == Node::kDofUy &&
            planeDofs[2].nodeIndex == 1 && planeDofs[2].component == Node::kDofUx,
            "plane element local DOF ordering changed");
    for (int equation = 1; equation <= static_cast<int>(dofs.numDofs()); ++equation) {
        const auto* reverse = dofs.nodeDof(equation);
        require(reverse && reverse->node->globalDof(reverse->component) == equation,
                "global DOF reverse lookup did not round-trip");
    }

    const DofManager& rebuilt = model.buildDofManager();
    require(rebuilt.numDofs() == nDofBefore &&
            rebuilt.locationVector(element(model, 106)) == oldLoc,
            "rebuilding the DOF map changed equation count or element ordering");
}

void testOutOfRangeDofRejected() {
    FemModle model("OutOfRangeDOF");
    Part& part = model.createPart("INVALID");
    addNodes(model, part, 1, 1);
    part.addElement(std::make_unique<TestDofElement>(
        1, std::vector<int>{1}, Node::kMaxDof));
    model.finalizeElements();

    bool rejected = false;
    try {
        (void)model.buildDofManager();
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    const Node& badNode = node(model, 1);
    require(rejected && !model.dofManager().ready() && badNode.activeDofs().none() &&
            std::all_of(badNode.globalDofs().begin(), badNode.globalDofs().end(),
                        [](int equation) { return equation == -1; }),
            "out-of-range DOF was accepted or left partial numbering behind");
}

void testThermalShellDofLayouts() {
    ShellSection defSec("DEFAULT", "MAT", 1.0);
    require(defSec.temperatureDofCount() == 5,
            "homogeneous Simpson shell section did not use the Abaqus default of five points");

    ShellSection gaussSec("GAUSS", "MAT", 1.0);
    gaussSec.setIntegrationRule(ShellSection::IntegrationRule::Gauss);
    bool gaussErr = false;
    try {
        (void)gaussSec.temperatureDofCount();
    } catch (const std::logic_error&) {
        gaussErr = true;
    }
    require(gaussErr, "thermal shell section incorrectly accepted Gauss integration");

    ShellSection badSec("INVALID", "MAT", 1.0);
    badSec.setIntegrationPointsThroughThickness(4);
    bool evenErr = false;
    try {
        (void)badSec.temperatureDofCount();
    } catch (const std::logic_error&) {
        evenErr = true;
    }
    require(evenErr, "thermal shell section incorrectly accepted an even Simpson point count");

    FemModle model("ThermalShellDOFs");
    addShellElement(model, "S3T", "S3T_PART", 201, 1, 3, 3);
    addShellElement(model, "S3RT", "S3RT_PART", 202, 4, 3, 5);
    addShellElement(model, "S4T", "S4T_PART", 203, 7, 4, 3);
    addShellElement(model, "S4RT", "S4RT_PART", 204, 11, 4, 5);
    addShellElement(model, "S8RT", "S8RT_PART", 205, 15, 8, 3);
    addShellElement(model, "S4RT", "COMPOSITE_S4RT", 206, 23, 4, 0, {3, 3});

    model.finalizeElements();
    const DofManager& dofs = model.buildDofManager();

    // S3T: 3*9; S3RT: 3*11; S4T: 4*9; S4RT: 4*11;
    // S8RT: 8*6 + 4*3 (temperature only at corners);
    // composite S4RT: 4*(6 + 5), sharing the temperature DOFs at the ply interface.
    require(dofs.numDofs() == 244, "thermal shell global DOF count is incorrect");

    for (int nodeId : {1, 4, 7, 11}) {
        const Node& shellNode = node(model, nodeId);
        require(shellNode.globalDofForInputComponent(1) > 0 &&
                shellNode.globalDofForInputComponent(6) > 0 &&
                shellNode.globalDofForInputComponent(11) > 0,
                "coupled shell did not activate its mechanical and first temperature DOFs");
    }
    require(node(model, 4).globalDofForInputComponent(15) > 0 &&
            node(model, 4).globalDofForInputComponent(16) == -1,
            "S3RT did not use the section's five through-thickness temperature points");

    for (int nodeId = 15; nodeId <= 18; ++nodeId)
        require(node(model, nodeId).globalDofForInputComponent(13) > 0,
                "S8RT corner node is missing its temperature DOF");
    for (int nodeId = 19; nodeId <= 22; ++nodeId) {
        const Node& midNode = node(model, nodeId);
        require(midNode.globalDofForInputComponent(1) > 0 &&
                midNode.globalDofForInputComponent(6) > 0 &&
                midNode.globalDofForInputComponent(11) == -1,
                "S8RT midside node incorrectly received a temperature DOF");
    }

    const auto* shellS4RT = dynamic_cast<const ShellElement*>(&element(model, 204));
    const auto* shellSec = shellS4RT
        ? dynamic_cast<const ShellSection*>(shellS4RT->section()) : nullptr;
    require(shellSec && shellSec->temperatureDofCount() == 5,
            "S4RT shell section did not preserve its thickness integration rule");
    require(!element(model, 204).dofLayout().has_value(),
            "section-dependent shell exposed a misleading section-free base layout");
    const auto fullLayout = element(model, 204).dofLayout(shellSec);
    require(fullLayout && fullLayout->entries.size() == 44,
            "section-aware shell layout omitted thickness temperature DOFs");
    require(dofs.locationVector(element(model, 201)).size() == 27 &&
            dofs.locationVector(element(model, 202)).size() == 33 &&
            dofs.locationVector(element(model, 203)).size() == 36 &&
            dofs.locationVector(element(model, 204)).size() == 44 &&
            dofs.locationVector(element(model, 205)).size() == 60 &&
            dofs.locationVector(element(model, 206)).size() == 44,
            "thermal shell local location-vector sizes are incorrect");
}

// 同一节点集跨越平面、空间、壳、梁和热力实体。绑定前后均不应新增自由度。
void testSupports(const std::filesystem::path& deck) {
    {
        std::ofstream out(deck);
        out << "*NODE\n";
        for (int i=1; i<=32; ++i) out << i << ", " << i << ", 0., 0.\n";
        out << "*ELEMENT, TYPE=CPS4\n1,1,2,3,4\n"
               "*ELEMENT, TYPE=B21\n2,5,6\n"
               "*ELEMENT, TYPE=B31\n3,7,8\n"
               "*ELEMENT, TYPE=S4R\n4,9,10,11,12\n"
               "*ELEMENT, TYPE=C3D8R\n5,13,14,15,16,17,18,19,20\n"
               "*ELEMENT, TYPE=C3D8RT\n6,21,22,23,24,25,26,27,28\n"
               "*ELEMENT, TYPE=C3D4T\n7,29,30,31,32\n"
               "*NSET,NSET=ENDS\n1,5,7,9,13,21,29\n"
               "*BOUNDARY\nENDS, ENCASTRE\n"
               "*STEP,NAME=CLAMP\n*DYNAMIC,EXPLICIT\n,1.\n*END STEP\n"
               "*STEP,NAME=PIN\n*DYNAMIC,EXPLICIT\n,1.\n"
               "*BOUNDARY,OP=NEW\nENDS, PINNED\n"
               "*BOUNDARY,OP=NEW,TYPE=VELOCITY\n8,5,,105.\n*END STEP\n"
               "*STEP,NAME=KEEP\n*DYNAMIC,EXPLICIT\n,1.\n"
               "*BOUNDARY\n8,6\n*END STEP\n"
               "*STEP,NAME=RESET\n*DYNAMIC,EXPLICIT\n,1.\n"
               "*BOUNDARY,OP=NEW\n1,2\n*END STEP\n";
        require(out.good(), "failed to write mixed boundary deck");
    }
    FemModle model;
    require(model.loadFromInp(deck.string()), "mixed boundary deck failed");
    model.buildDofManager();
    const auto& steps = model.steps();
    require(steps.size()==4, "incorrect step count");
    const auto clamp = model.nodeBCs(*steps[0]);
    const auto pin = model.nodeBCs(*steps[1]);
    const auto keep = model.nodeBCs(*steps[2]);
    const auto reset = model.nodeBCs(*steps[3]);
    for (int id : {1,5,7,9,13,21,29}) {
        const Node& n = node(model,id);
        for (int c=0; c<Node::kMaxDof; ++c) {
            const int eq = n.solveDof(c);
            if (eq<=0) continue;
            require(bool(clamp.at(eq-1))==(c<6), "incorrect ENCASTRE component");
            require(bool(pin.at(eq-1))==(c<3), "incorrect PINNED component");
            require(keep.at(eq-1)==pin.at(eq-1), "lost propagated support");
            require(bool(reset.at(eq-1))==(id==1 && c==1), "OP=NEW retained a support");
        }
    }
    const int ry = node(model,8).solveDof(4)-1;
    const int rz = node(model,8).solveDof(5)-1;
    require(keep.at(ry) && keep.at(ry)->isVelocity() && keep.at(ry)->value()==105.,
            "missing inherited velocity");
    require(!pin.at(rz) && keep.at(rz) && !reset.at(ry), "incorrect single-component binding");
}

void testInpRunPath() {
    namespace fs = std::filesystem;
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const fs::path directory = fs::temp_directory_path() /
        ("DGFEM_DofManagerFields_" + std::to_string(stamp));
    fs::create_directories(directory);
    const fs::path deck = directory / "thermal_shell.inp";

    try {
        {
            std::ofstream out(deck);
            require(out.good(), "failed to create thermal-shell DOF INP test deck");
            out << "*HEADING\n"
                   "Thermal and coupled-shell DOF run-path regression\n"
                   "*NODE\n"
                   "1, 0., 0.\n"
                   "2, 1., 0.\n"
                   "3, 1., 1.\n"
                   "4, 0., 1.\n"
                   "5, 0., 0., 0.\n"
                   "6, 1., 0., 0.\n"
                   "7, 1., 1., 0.\n"
                   "8, 0., 1., 0.\n"
                   "*ELEMENT, TYPE=DC2D4, ELSET=THERMAL\n"
                   "1, 1, 2, 3, 4\n"
                   "*ELEMENT, TYPE=S4RT, ELSET=THERMAL_SHELL\n"
                   "2, 5, 6, 7, 8\n"
                   "*MATERIAL, NAME=MAT\n"
                   "*ELASTIC\n"
                   "1000., 0.3\n"
                   "*SHELL SECTION, ELSET=THERMAL_SHELL, MATERIAL=MAT\n"
                   "1., 3\n";
            require(out.good(), "failed to write thermal-shell DOF INP test deck");
        }

        FemModle model("ThermalRunPath");
        require(model.loadFromInp(deck.string()), "thermal-shell DOF INP failed to load");
        model.run();
        require(model.dofManager().ready() && model.dofManager().numDofs() == 40,
                "normal model run did not build thermal and shell equations");
        for (int id = 1; id <= 4; ++id) {
            const Node& loadedNode = node(model, id);
            require(loadedNode.globalDofForInputComponent(11) > 0 &&
                    loadedNode.globalDofForInputComponent(1) == -1,
                    "INP thermal element activated an incorrect nodal DOF set");
        }
        for (int id = 5; id <= 8; ++id) {
            const Node& loadedNode = node(model, id);
            require(loadedNode.globalDofForInputComponent(1) > 0 &&
                    loadedNode.globalDofForInputComponent(6) > 0 &&
                    loadedNode.globalDofForInputComponent(11) > 0 &&
                    loadedNode.globalDofForInputComponent(13) > 0 &&
                    loadedNode.globalDofForInputComponent(14) == -1,
                    "INP S4RT did not activate the section-defined shell thermal DOFs");
        }
        require(model.dofManager().locationVector(element(model, 1)).size() == 4 &&
                model.dofManager().locationVector(element(model, 2)).size() == 36,
                "INP thermal-shell local location vectors have incorrect sizes");
        testSupports(directory / "supports.inp");

        // 只初始化下一步。STEP TIME 应停在定义步终点，TOTAL TIME 按总时间继续。
        const auto path = directory / "inherit.inp";
        {
            std::ofstream out(path);
            out << "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n"
                   "*ELEMENT,TYPE=B31\n1,1,2\n"
                   "*AMPLITUDE,NAME=LOCAL\n0.,0.,1.,1.\n"
                   "*AMPLITUDE,NAME=GLOBAL,TIME=TOTAL TIME\n0.,0.,2.,2.\n"
                   "*STEP,NAME=FIRST\n*DYNAMIC,EXPLICIT\n,1.\n"
                   "*BOUNDARY,TYPE=VELOCITY,AMPLITUDE=LOCAL\n1,1,1,2.\n"
                   "*BOUNDARY,TYPE=VELOCITY,AMPLITUDE=GLOBAL\n2,1,1,2.\n*END STEP\n"
                   "*STEP,NAME=NEXT\n*DYNAMIC,EXPLICIT\n,1.\n*END STEP\n";
        }
        TimeControl clock;
        FemModle next;
        require(next.loadFromInp(path.string()), "amplitude inheritance input failed");
        next.buildDofManager();
        Step& step = *next.steps().at(1);
        clock.beginStep(1.,1.);
        step.setTimeControl(&clock);
        next.initModelState(step);
        const auto* local = next.nodeBC(node(next,1).solveDof(0)-1);
        const auto* total = next.nodeBC(node(next,2).solveDof(0)-1);
        require(local && next.bcValue(*local,0.5,clock)==2., "inherited step amplitude restarted");
        require(total && next.bcValue(*total,0.5,clock)==3., "total time amplitude stopped");
    } catch (...) {
        std::error_code ignored;
        fs::remove_all(directory, ignored);
        throw;
    }

    std::error_code ignored;
    fs::remove_all(directory, ignored);
}
} // namespace

int main() {
    try {
        testAbaqusFieldDofNumbering();
        testOutOfRangeDofRejected();
        testThermalShellDofLayouts();
        testInpRunPath();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "DofManagerFields test failure: " << error.what() << '\n';
        return 1;
    }
}
