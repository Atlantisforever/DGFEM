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

private:
    int component_;
};

void testAbaqusFieldDofNumbering() {
    FemModle model("FieldDOF");

    Part& thermalPart = model.createPart("THERMAL");
    addNodes(model, thermalPart, 1, 4);
    thermalPart.addElement(createElementByType("DC2D4", 101, {1, 2, 3, 4}));

    Part& thermoMechanicalPart = model.createPart("THERMO_MECHANICAL");
    addNodes(model, thermoMechanicalPart, 5, 8);
    thermoMechanicalPart.addElement(createElementByType(
        "C3D8T", 102, {5, 6, 7, 8, 9, 10, 11, 12}));

    Part& porePressurePart = model.createPart("PORE_PRESSURE");
    addNodes(model, porePressurePart, 13, 8);
    porePressurePart.addElement(createElementByType(
        "C3D8P", 103, {13, 14, 15, 16, 17, 18, 19, 20}));

    Part& acousticPart = model.createPart("ACOUSTIC");
    addNodes(model, acousticPart, 21, 2);
    acousticPart.addElement(createElementByType("AC1D2", 104, {21, 22}));

    Part& highDofPart = model.createPart("HIGH_DOF");
    addNodes(model, highDofPart, 23, 1);
    highDofPart.addElement(std::make_unique<TestDofElement>(
        105, std::vector<int>{23}, Node::dofIndexFromAbaqusNumber(34)));

    Part& mixedPart = model.createPart("MIXED");
    addNodes(model, mixedPart, 24, 4);
    mixedPart.addElement(createElementByType("CPS4", 106, {24, 25, 26, 27}));
    mixedPart.addElement(createElementByType("DC2D4", 107, {24, 25, 26, 27}));

    Part& thermalLinePart = model.createPart("THERMAL_LINE");
    addNodes(model, thermalLinePart, 28, 2);
    thermalLinePart.addElement(createElementByType("DC1D2", 108, {28, 29}));

    Part& axisymmetricPart = model.createPart("AXISYMMETRIC_THERMO_MECHANICAL");
    addNodes(model, axisymmetricPart, 30, 4);
    axisymmetricPart.addElement(createElementByType("CAX4RT", 109, {30, 31, 32, 33}));

    Part& acousticSolidPart = model.createPart("ACOUSTIC_SOLID");
    addNodes(model, acousticSolidPart, 34, 8);
    acousticSolidPart.addElement(createElementByType(
        "AC3D8", 110, {34, 35, 36, 37, 38, 39, 40, 41}));

    Part& acousticInfinitePart = model.createPart("ACOUSTIC_INFINITE");
    addNodes(model, acousticInfinitePart, 42, 8);
    acousticInfinitePart.addElement(createElementByType(
        "ACIN3D8", 111, {42, 43, 44, 45, 46, 47, 48, 49}));

    model.finalizeElements();
    const DofManager& dofs = model.buildDofManager();

    // 4 thermal + 8*(3 translation + temperature) + 8*(3 translation + pressure)
    // + 2 acoustic pressure + 1 DOF-34 + 4*(two translations + temperature)
    // + 2 thermal + 4*(two translations + temperature) + 8 + 8 acoustic pressure.
    require(dofs.numDofs() == 113, "unexpected global equation count for mixed-field DOFs");

    const Node& thermalNode = node(model, 1);
    require(thermalNode.globalDofForInputComponent(11) > 0 &&
            thermalNode.globalDofForInputComponent(1) == -1,
            "thermal element did not activate only temperature DOF 11");

    const Node& thermoMechanicalNode = node(model, 5);
    require(thermoMechanicalNode.globalDofForInputComponent(1) > 0 &&
            thermoMechanicalNode.globalDofForInputComponent(2) > 0 &&
            thermoMechanicalNode.globalDofForInputComponent(3) > 0 &&
            thermoMechanicalNode.globalDofForInputComponent(11) > 0 &&
            thermoMechanicalNode.globalDofForInputComponent(4) == -1,
            "thermo-mechanical element produced an incorrect nodal DOF set");

    const Node& porePressureNode = node(model, 13);
    require(porePressureNode.globalDofForInputComponent(8) > 0 &&
            porePressureNode.globalDofForInputComponent(11) == -1,
            "pore-pressure element did not activate DOF 8 correctly");

    const Node& acousticNode = node(model, 21);
    require(acousticNode.globalDofForInputComponent(8) > 0 &&
            acousticNode.globalDofForInputComponent(1) == -1,
            "acoustic element did not activate pressure DOF 8 correctly");

    const Node& highDofNode = node(model, 23);
    require(highDofNode.globalDofForInputComponent(34) > 0 &&
            highDofNode.globalDofForInputComponent(35) == -1,
            "DofManager did not number the highest standard Abaqus DOF slot");

    const Node& sharedNode = node(model, 24);
    require(sharedNode.globalDofForInputComponent(1) > 0 &&
            sharedNode.globalDofForInputComponent(2) > 0 &&
            sharedNode.globalDofForInputComponent(11) > 0 &&
            sharedNode.globalDofForInputComponent(3) == -1,
            "shared-node activation did not form the union of element DOF layouts");

    const Node& thermalLineNode = node(model, 28);
    require(thermalLineNode.globalDofForInputComponent(11) > 0 &&
            thermalLineNode.globalDofForInputComponent(1) == -1,
            "DC1D2 did not activate temperature DOF 11");

    const Node& axisymmetricNode = node(model, 30);
    require(axisymmetricNode.globalDofForInputComponent(1) > 0 &&
            axisymmetricNode.globalDofForInputComponent(2) > 0 &&
            axisymmetricNode.globalDofForInputComponent(11) > 0 &&
            axisymmetricNode.globalDofForInputComponent(3) == -1,
            "CAX4RT did not activate its radial, axial, and temperature DOFs");

    const Node& acousticSolidNode = node(model, 34);
    const Node& acousticInfiniteNode = node(model, 42);
    require(acousticSolidNode.globalDofForInputComponent(8) > 0 &&
            acousticSolidNode.globalDofForInputComponent(1) == -1 &&
            acousticInfiniteNode.globalDofForInputComponent(8) > 0 &&
            acousticInfiniteNode.globalDofForInputComponent(1) == -1,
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

    const auto originalDofCount = dofs.numDofs();
    const auto originalLocation = dofs.locationVector(element(model, 106));
    const auto& planeLayout = dofs.layout(element(model, 106)).entries;
    require(planeLayout.size() == 8 &&
            planeLayout[0].nodeIndex == 0 && planeLayout[0].component == Node::kDofUx &&
            planeLayout[1].nodeIndex == 0 && planeLayout[1].component == Node::kDofUy &&
            planeLayout[2].nodeIndex == 1 && planeLayout[2].component == Node::kDofUx,
            "plane element local DOF ordering changed");
    for (int equation = 1; equation <= static_cast<int>(dofs.numDofs()); ++equation) {
        const auto* reverse = dofs.nodeDof(equation);
        require(reverse && reverse->node->globalDof(reverse->component) == equation,
                "global DOF reverse lookup did not round-trip");
    }

    const DofManager& rebuilt = model.buildDofManager();
    require(rebuilt.numDofs() == originalDofCount &&
            rebuilt.locationVector(element(model, 106)) == originalLocation,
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
    const Node& invalidNode = node(model, 1);
    require(rejected && !model.dofManager().ready() && invalidNode.activeDofs().none() &&
            std::all_of(invalidNode.globalDofs().begin(), invalidNode.globalDofs().end(),
                        [](int equation) { return equation == -1; }),
            "out-of-range DOF was accepted or left partial numbering behind");
}

void testThermalShellDofLayouts() {
    ShellSection defaultSection("DEFAULT", "MAT", 1.0);
    require(defaultSection.temperatureDofCount() == 5,
            "homogeneous Simpson shell section did not use the Abaqus default of five points");

    ShellSection gaussSection("GAUSS", "MAT", 1.0);
    gaussSection.setIntegrationRule(ShellSection::IntegrationRule::Gauss);
    bool rejectedGauss = false;
    try {
        (void)gaussSection.temperatureDofCount();
    } catch (const std::logic_error&) {
        rejectedGauss = true;
    }
    require(rejectedGauss, "thermal shell section incorrectly accepted Gauss integration");

    ShellSection invalidSection("INVALID", "MAT", 1.0);
    invalidSection.setIntegrationPointsThroughThickness(4);
    bool rejectedEvenCount = false;
    try {
        (void)invalidSection.temperatureDofCount();
    } catch (const std::logic_error&) {
        rejectedEvenCount = true;
    }
    require(rejectedEvenCount, "thermal shell section incorrectly accepted an even Simpson point count");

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
        const Node& midsideNode = node(model, nodeId);
        require(midsideNode.globalDofForInputComponent(1) > 0 &&
                midsideNode.globalDofForInputComponent(6) > 0 &&
                midsideNode.globalDofForInputComponent(11) == -1,
                "S8RT midside node incorrectly received a temperature DOF");
    }

    const auto* shellS4RT = dynamic_cast<const ShellElement*>(&element(model, 204));
    const auto* shellSection = shellS4RT
        ? dynamic_cast<const ShellSection*>(shellS4RT->section()) : nullptr;
    require(shellSection && shellSection->temperatureDofCount() == 5,
            "S4RT shell section did not preserve its thickness integration rule");
    require(!element(model, 204).dofLayout().has_value(),
            "section-dependent shell exposed a misleading section-free base layout");
    const auto fullShellLayout = element(model, 204).dofLayout(shellSection);
    require(fullShellLayout && fullShellLayout->entries.size() == 44,
            "section-aware shell layout omitted thickness temperature DOFs");
    require(dofs.locationVector(element(model, 201)).size() == 27 &&
            dofs.locationVector(element(model, 202)).size() == 33 &&
            dofs.locationVector(element(model, 203)).size() == 36 &&
            dofs.locationVector(element(model, 204)).size() == 44 &&
            dofs.locationVector(element(model, 205)).size() == 60 &&
            dofs.locationVector(element(model, 206)).size() == 44,
            "thermal shell local location-vector sizes are incorrect");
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
