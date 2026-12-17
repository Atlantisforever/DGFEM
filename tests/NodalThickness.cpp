#include "Core/Node.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S3.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S4.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S4R.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S6.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S8.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S8R.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.h"
#include "EngineModle/FEMModel/section/ShellSection.h"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using namespace DGFEM;
namespace fs = std::filesystem;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void near(double actual, double expected, const std::string& message) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1.e-10)
        throw std::runtime_error(message + ": expected " + std::to_string(expected) +
                                 ", got " + std::to_string(actual));
}

class WorkDirectory {
public:
    WorkDirectory() {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        path_ = fs::temp_directory_path() / ("DGFEM_NodalThickness_" + std::to_string(stamp));
        fs::create_directories(path_);
    }
    ~WorkDirectory() {
        std::error_code ignored;
        fs::remove_all(path_, ignored);
    }
    const fs::path& path() const { return path_; }

private:
    fs::path path_;
};

class CaptureDiagnostics {
public:
    CaptureDiagnostics() : original_(std::cerr.rdbuf(buffer_.rdbuf())) {}
    ~CaptureDiagnostics() { std::cerr.rdbuf(original_); }
    std::string text() const { return buffer_.str(); }

private:
    std::ostringstream buffer_;
    std::streambuf* original_;
};

fs::path writeDeck(const WorkDirectory& work, const std::string& name,
                   const std::string& contents) {
    const auto path = work.path() / (name + ".inp");
    std::ofstream out(path);
    require(out.good(), "failed to create test INP: " + path.string());
    out << contents;
    require(out.good(), "failed to write test INP: " + path.string());
    return path;
}

const Part& onlyPart(FemModle& model, const std::string& name = "PLATE") {
    const Part* part = model.findPart(name);
    require(part != nullptr, "expected Part not found: " + name);
    return *part;
}

const ShellElement& shell(const Part& part, int id = 1) {
    const Element* element = part.findElement(id);
    const auto* result = dynamic_cast<const ShellElement*>(element);
    require(result != nullptr, "expected shell element not found");
    return *result;
}

const char* kMaterial = R"(
*MATERIAL, NAME=MAT
*ELASTIC
1000., 0.3
)";

std::string partPrefix(const char* elementType, const char* nodalThickness,
                       const char* sectionOptions, const char* sectionData,
                       const char* extraNodes = "") {
    std::ostringstream deck;
    deck << "*PART, NAME=PLATE\n"
         << "*NODE\n"
         << "1, 0., 0.\n"
         << "2, 1., 0.\n"
         << "3, 1., 1.\n"
         << "4, 0., 1.\n";
    if (std::string(elementType) == "S8") {
        deck << "5, 0.5, 0.\n"
             << "6, 1., 0.5\n"
             << "7, 0.5, 1.\n"
             << "8, 0., 0.5\n";
    }
    deck << extraNodes;
    deck << "*ELEMENT, TYPE=" << elementType << ", ELSET=EALL\n"
         << "1";
    const int nodeCount = std::string(elementType) == "S8" ? 8 : 4;
    for (int id = 1; id <= nodeCount; ++id) deck << ", " << id;
    deck << '\n'
         << nodalThickness
         << "*SHELL SECTION, ELSET=EALL, MATERIAL=MAT"
         << sectionOptions << '\n'
         << sectionData << '\n'
         << "*END PART\n"
         << kMaterial;
    return deck.str();
}

void testNodeSetGenerateAndInterpolation(const WorkDirectory& work) {
    const std::string nodal =
        "*NSET, NSET=START\n1, 3, 5\n"
        "*NSET, NSET=FINISH\n3, 5\n"
        "*NODAL THICKNESS\n"
        "1, 1.\n"
        "3, 3.\n"
        "5, 5.\n"
        "*NODAL THICKNESS, GENERATE\n"
        "START, FINISH, 2, 1\n";
    auto path = writeDeck(work, "generate_sets",
                          partPrefix("S4", nodal.c_str(), ", NODAL THICKNESS", "1.",
                                     "5, 2., 0.\n"));

    FemModle model;
    require(model.loadFromInp(path.string()), "GENERATE/NSET test deck failed to load");
    const Part& part = onlyPart(model);
    const auto& element = shell(part);
    const double expected[] = {1., 2., 3., 4.};
    for (int i = 0; i < 4; ++i)
        near(*element.node(i)->nodalThickness(), expected[i],
             "GENERATE did not assign the expected nodal value");

    const double g = 1.0 / std::sqrt(3.0);
    near(element.numIntegrationPoints(), 4., "S4 integration-point count changed");
    near(element.thicknessAtIntegrationPoint(0), 2.5 - g - 0.5 * g * g,
         "S4 first-point thickness interpolation is wrong");
    near(element.sectionThickness(), 2.5, "S4 center thickness interpolation is wrong");
}

void testNsetScalarAndSectionGate(const WorkDirectory& work) {
    const std::string nodal =
        "*NSET, NSET=ALLN\n1, 2, 3, 4\n"
        "*NODAL THICKNESS\nALLN, 2.25\n";
    auto nodalPath = writeDeck(work, "nset_scalar",
                               partPrefix("S4R", nodal.c_str(), ", NODAL THICKNESS", "1."));
    FemModle nodalModel;
    require(nodalModel.loadFromInp(nodalPath.string()), "NSET thickness deck failed to load");
    const auto& nodalElem = shell(onlyPart(nodalModel));
    near(*nodalElem.node(0)->nodalThickness(), 2.25, "NSET scalar thickness was not assigned");
    near(nodalElem.thicknessAtIntegrationPoint(0), 2.25,
         "enabled section did not use the nodal thickness field");

    auto uniPath = writeDeck(work, "section_gate",
                                 partPrefix("S4R", nodal.c_str(), "", "7."));
    FemModle uniModel;
    require(uniModel.loadFromInp(uniPath.string()), "uniform-section deck failed to load");
    const auto& uniElem = shell(onlyPart(uniModel));
    near(*uniElem.node(0)->nodalThickness(), 2.25,
         "reader discarded nodal data when the section did not enable it");
    near(uniElem.thicknessAtIntegrationPoint(0), 7.,
         "section without NODAL THICKNESS incorrectly used nodal values");
}

void testMissingNodalValuesRejected(const WorkDirectory& work) {
    const std::string nodal =
        "*NODAL THICKNESS\n1, 1.\n2, 2.\n3, 3.\n";
    const auto path = writeDeck(work, "missing_nodal_value",
                                partPrefix("S4R", nodal.c_str(), ", NODAL THICKNESS", "1."));
    FemModle model;
    CaptureDiagnostics diag;
    require(!model.loadFromInp(path.string()), "shell with a missing nodal thickness was accepted");
    require(diag.text().find("NODAL THICKNESS missing at INP node 4") != std::string::npos,
            "missing nodal thickness diagnostic did not identify the node");
}

void testInvalidNodalValueRejected(const WorkDirectory& work) {
    const std::string nodal =
        "*NODAL THICKNESS\n"
        "1, 1.\n"
        "2, 0.\n"
        "3, 3.\n"
        "4, 4.\n";
    const auto path = writeDeck(work, "invalid_nodal_value",
                                partPrefix("S4R", nodal.c_str(), ", NODAL THICKNESS", "1."));
    FemModle model;
    CaptureDiagnostics diag;
    require(!model.loadFromInp(path.string()), "zero nodal thickness was accepted");
    const std::string messages = diag.text();
    require(messages.find("invalid data row") != std::string::npos &&
            messages.find("NODAL THICKNESS missing at INP node 2") != std::string::npos,
            "invalid thickness did not produce input and section diagnostics");
}

void testInstanceInheritanceAndOverride(const WorkDirectory& work) {
    const auto path = writeDeck(work, "instance_override", R"(
*PART, NAME=PLATE
*NODE
1, 0., 0.
2, 1., 0.
3, 1., 1.
4, 0., 1.
*ELEMENT, TYPE=S4R, ELSET=EALL
1, 1, 2, 3, 4
*NODAL THICKNESS
1, 1.
2, 2.
3, 3.
4, 4.
*SHELL SECTION, ELSET=EALL, MATERIAL=MAT, NODAL THICKNESS
1.
*END PART
*MATERIAL, NAME=MAT
*ELASTIC
1000., 0.3
*ASSEMBLY, NAME=ASSEMBLY
*INSTANCE, NAME=A, PART=PLATE
*NODAL THICKNESS
1, 5.
*END INSTANCE
*INSTANCE, NAME=B, PART=PLATE
*END INSTANCE
*END ASSEMBLY
)");

    FemModle model;
    require(model.loadFromInp(path.string()), "Part/Instance thickness deck failed to load");
    const Part* a = model.findInstancePart("A", "PLATE");
    const Part* b = model.findInstancePart("B", "PLATE");
    require(a && b, "expected calculation Parts for both instances");
    near(*a->findDeclaredNodeByInputId(1)->nodalThickness(), 5.,
         "instance-local thickness did not override the source Part value");
    near(*b->findDeclaredNodeByInputId(1)->nodalThickness(), 1.,
         "instance override leaked into a sibling instance");
    near(shell(*a).thicknessAtIntegrationPoint(0), 3.5,
         "instance A did not use its overridden thickness field");
    near(shell(*b).thicknessAtIntegrationPoint(0), 2.5,
         "instance B did not inherit the source Part thickness field");
}

void testAdaptiveMass(const WorkDirectory& work) {
    const auto path = writeDeck(work, "adaptive_mass", R"(
*PART, NAME=PLATE
*NODE
1, 0., 0.
2, 1., 0.
3, 1., 1.
4, 0., 1.
5, 2., 0.
6, 2., 1.
7, 3., 0.
8, 3., 1.
*ELEMENT, TYPE=S4R, ELSET=EALL
1, 1, 2, 3, 4
2, 2, 5, 6, 3
*SHELL SECTION, ELSET=EALL, MATERIAL=MAT
0.1
*END PART
*MATERIAL, NAME=MAT
*DENSITY
2.
*ELASTIC
1000., 0.3
*ASSEMBLY, NAME=ASSEMBLY
*INSTANCE, NAME=A, PART=PLATE
*END INSTANCE
*END ASSEMBLY
)");
    FemModle model;
    require(model.loadFromInp(path.string()), "adaptive mass deck failed to load");
    Part* part = model.findInstancePart("A", "PLATE");
    require(part, "adaptive mass Part not found");
    Element* left = part->findElement(1);
    Node* shared = part->findDeclaredNodeByInputId(2);
    Node* right = part->findDeclaredNodeByInputId(5);
    require(left && shared && right, "adaptive mass connectivity missing");
    model.buildDofManager();
    model.assembleMass();
    const double base = right->dofMass(0);
    near(base, 0.05, "unexpected unit shell nodal mass");
    near(shared->dofMass(0), 2. * base, "missing shared-node mass");

    for (bool active : {false, true}) {
        model.setMeshActive(*left, active);
        model.setMeshActive(*left->node(0), active);
        model.setMeshActive(*left->node(3), active);
        model.buildAdaptiveDofs();
        model.updateMass({left, left});
        near(shared->dofMass(0), active ? 2. * base : base, "local update lost a neighbor contribution");
        near(right->dofMass(0), base, "local update changed an unaffected node");
        std::vector<double> local;
        for (const Node* node : model.nodes())
            for (int comp = 0; comp < Node::kNDof; ++comp) local.push_back(node->dofMass(comp));
        model.assembleMass();
        std::size_t i = 0;
        for (const Node* node : model.nodes())
            for (int comp = 0; comp < Node::kNDof; ++comp) {
                near(node->dofMass(comp), local[i++], "local and full mass or inertia differ");
            }
    }

    // 同号换接后，共边节点只保留未换接单元的贡献。
    const std::vector<int> conn{right->getId(), part->findDeclaredNodeByInputId(7)->getId(),
                                part->findDeclaredNodeByInputId(8)->getId(),
                                part->findDeclaredNodeByInputId(6)->getId()};
    Element& swapped = part->addElement(std::make_unique<S4R>(1, conn));
    model.finalizeElements();
    model.buildAdaptiveDofs();
    model.updateMass({&swapped});
    near(shared->dofMass(0), base, "old connectivity retained a stale mass contribution");
    near(right->dofMass(0), 2. * base, "replacement element mass was not assembled");
}

std::vector<std::pair<double, double>> triangleNaturalNodes(int count) {
    std::vector<std::pair<double, double>> result{{0., 0.}, {1., 0.}, {0., 1.}};
    if (count == 6) {
        result.insert(result.end(), {{0.5, 0.}, {0.5, 0.5}, {0., 0.5}});
    }
    return result;
}

std::vector<std::pair<double, double>> quadrilateralNaturalNodes(int count) {
    std::vector<std::pair<double, double>> result{
        {-1., -1.}, {1., -1.}, {1., 1.}, {-1., 1.}};
    if (count == 8) {
        result.insert(result.end(), {{0., -1.}, {1., 0.}, {0., 1.}, {-1., 0.}});
    }
    return result;
}

void verifyInterpolation(ShellElement& element,
                         const std::vector<std::pair<double, double>>& naturalNodes,
                         bool triangle, ShellSection& section, ElasticMaterial& material) {
    std::vector<std::unique_ptr<Node>> ownedNodes;
    std::vector<Node*> nodes;
    for (std::size_t i = 0; i < naturalNodes.size(); ++i) {
        const auto [xi, eta] = naturalNodes[i];
        auto node = std::make_unique<Node>(static_cast<int>(i + 1), xi, eta, 0.);
        node->setNodalThickness(2.0 + 0.4 * xi - 0.3 * eta);
        nodes.push_back(node.get());
        ownedNodes.push_back(std::move(node));
    }
    element.setNodePointers(nodes);
    element.setSection(&section);
    element.initializeIntegrationPoints(material);
    require(element.numIntegrationPoints() > 0, "shell quadrature points were not initialized");
    for (int g = 0; g < element.numIntegrationPoints(); ++g) {
        const auto& natural = element.integrationPoint(g)->naturalCoords();
        const double expected = 2.0 + 0.4 * natural[0] - 0.3 * natural[1];
        near(element.thicknessAtIntegrationPoint(g), expected,
             "shape-function thickness interpolation failed for " + element.type());
    }
    const double center = triangle ? 1.0 / 3.0 : 0.0;
    near(element.thicknessAt(center, center), 2.0 + 0.4 * center - 0.3 * center,
         "center thickness interpolation failed for " + element.type());
}

void testShellShapeFunctionsAndCompositeScaling() {
    ShellSection section("EALL", "MAT", 1.);
    section.setUsesNodalThickness();
    ElasticMaterial material("MAT", 1000., 0.3);

    S3 tri3(1, {1, 2, 3});
    S6 tri6(2, {1, 2, 3, 4, 5, 6});
    S4 quad4(3, {1, 2, 3, 4});
    S4R quad4r(4, {1, 2, 3, 4});
    S8 quad8(5, {1, 2, 3, 4, 5, 6, 7, 8});
    S8R quad8r(6, {1, 2, 3, 4, 5, 6, 7, 8});
    verifyInterpolation(tri3, triangleNaturalNodes(3), true, section, material);
    verifyInterpolation(tri6, triangleNaturalNodes(6), true, section, material);
    verifyInterpolation(quad4, quadrilateralNaturalNodes(4), false, section, material);
    verifyInterpolation(quad4r, quadrilateralNaturalNodes(4), false, section, material);
    verifyInterpolation(quad8, quadrilateralNaturalNodes(8), false, section, material);
    verifyInterpolation(quad8r, quadrilateralNaturalNodes(8), false, section, material);

    ShellSection composite("EALL", true);
    composite.setUsesNodalThickness();
    composite.addLayer(0.2, 3, "MAT1");
    composite.addLayer(0.3, 3, "MAT2");
    S4R laminate(7, {1, 2, 3, 4});
    std::vector<Node> lamNodes{
        Node(1, 0., 0.), Node(2, 1., 0.), Node(3, 1., 1.), Node(4, 0., 1.)};
    const double nodalVals[] = {1., 2., 3., 4.};
    std::vector<Node*> lamPtrs;
    for (std::size_t i = 0; i < lamNodes.size(); ++i) {
        lamNodes[i].setNodalThickness(nodalVals[i]);
        lamPtrs.push_back(&lamNodes[i]);
    }
    laminate.setNodePointers(lamPtrs);
    laminate.setSection(&composite);
    laminate.initializeIntegrationPoints(material);
    const auto layers = laminate.layerThicknessesAtIntegrationPoint(0);
    require(layers.size() == 2, "composite layer thickness count is wrong");
    near(layers[0], 1., "first composite ply was not scaled proportionally");
    near(layers[1], 1.5, "second composite ply was not scaled proportionally");
}

void testCompositeSectionRead(const WorkDirectory& work) {
    const std::string nodal =
        "*NODAL THICKNESS\n"
        "1, 1.\n"
        "2, 2.\n"
        "3, 3.\n"
        "4, 4.\n";
    const auto path = writeDeck(
        work, "composite_section",
        partPrefix("S4R", nodal.c_str(), ", COMPOSITE, NODAL THICKNESS",
                   "0.2, 3, MAT1\n0.3, 3, MAT2"));
    FemModle model;
    require(model.loadFromInp(path.string()), "composite nodal-thickness deck failed to load");

    const auto& element = shell(onlyPart(model));
    const auto* section = dynamic_cast<const ShellSection*>(element.section());
    require(section && section->composite() && section->usesNodalThickness() &&
            section->layers().size() == 2,
            "composite shell section or NODAL THICKNESS option was not retained");
    require(section->layers()[0]->material == "MAT1" &&
            section->layers()[1]->material == "MAT2",
            "composite ply material labels were not retained");
    const auto scaled = section->layerThicknessesForTotal(element.thicknessAt(0., 0.));
    require(scaled.size() == 2, "composite layer scale returned the wrong number of plies");
    near(scaled[0], 1., "INP composite first ply was not scaled to the nodal total");
    near(scaled[1], 1.5, "INP composite second ply was not scaled to the nodal total");
}

} // namespace

int main() {
    try {
        WorkDirectory work;
        testNodeSetGenerateAndInterpolation(work);
        testNsetScalarAndSectionGate(work);
        testMissingNodalValuesRejected(work);
        testInvalidNodalValueRejected(work);
        testInstanceInheritanceAndOverride(work);
        testAdaptiveMass(work);
        testShellShapeFunctionsAndCompositeScaling();
        testCompositeSectionRead(work);
        std::cout << "NODAL THICKNESS focused tests passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "NODAL THICKNESS test failure: " << error.what() << '\n';
        return 1;
    }
}
