#include "Element.h"

#include <unordered_map>
#include <stdexcept>

#include "Node.h"
#include "Part.h"
#include "Section.h"
#include "Material.h"
#include "MaterialPointState.h"
#include "TimeControl.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS4.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S4R.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/ShellElement.h"
#include "../EngineModle/FEMModel/Element/Generic/GenericElement.h"
#include "../EngineModle/FEMModel/Element/Generic/ElementFamilies.h"
#include "../EngineModle/FEMModel/Element/Generic/SpecializedElements.h"
#include "../EngineModle/FEMModel/Element/Special/Gasket/GK3D8.h"
#include "../EngineModle/FEMModel/Element/Special/Gasket/GasketElements.h"
#include "../EngineModle/FEMModel/Element/Structural/Beam/BeamElement.h"
#include "../EngineModle/FEMModel/Element/Special/SpecialElement.h"
#include "../EngineModle/FEMModel/Element/Special/Cohesive/CohesiveElement.h"
#include "../EngineModle/FEMModel/Element/Special/Cohesive/COH3D8.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D4.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D8RT.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D4T.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D10.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D5.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D6.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D8.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D8R.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D20.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D20R.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S8R.h"
#include "../EngineModle/FEMModel/Element/Structural/Beam/B33.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS3.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS6.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS8.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE3.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE4.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE6.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE8.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX3.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX4.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX6.h"
#include "../EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX8.h"
#include "../EngineModle/FEMModel/Element/Structural/Rod/T2D2.h"
#include "../EngineModle/FEMModel/Element/Structural/Rod/T2D3.h"
#include "../EngineModle/FEMModel/Element/Structural/Rod/T3D2.h"
#include "../EngineModle/FEMModel/Element/Structural/Rod/T3D3.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S3.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S3R.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S4.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S6.h"
#include "../EngineModle/FEMModel/Element/Structural/Shell/S8.h"
#include "../EngineModle/FEMModel/Element/Structural/Beam/B21.h"
#include "../EngineModle/FEMModel/Element/Structural/Beam/B22.h"
#include "../EngineModle/FEMModel/Element/Structural/Beam/B31.h"
#include "../EngineModle/FEMModel/Element/Structural/Beam/B32.h"
#include "../EngineModle/FEMModel/Element/Special/Cohesive/COH2D4.h"
#include "../EngineModle/FEMModel/Element/Special/Cohesive/COH2D6.h"
#include "../EngineModle/FEMModel/Element/Special/Cohesive/COH3D6.h"
#include "../EngineModle/FEMModel/Element/Special/Connector/CONN3D2.h"
#include "../EngineModle/FEMModel/Element/Special/Mass/MASS.h"
#include "../EngineModle/FEMModel/Element/Special/Mass/ROTARYI.h"
#include "../EngineModle/FEMModel/Element/Special/Spring/SPRING1.h"
#include "../EngineModle/FEMModel/Element/Special/Spring/SPRING2.h"
#include "../EngineModle/FEMModel/Element/Special/Spring/SPRINGA.h"
#include "../EngineModle/FEMModel/Element/Special/Rigid/R3D3.h"
#include "../EngineModle/FEMModel/Element/Special/Rigid/R3D4.h"

#include <algorithm>
#include <cctype>
#include <memory>
#include <stdexcept>
#include <string>

namespace DGFEM {
ContactFace Element::contactFace(const std::string& label) const {
    throw std::runtime_error("unsupported contact face " + label + " on " + type());
}


std::optional<std::array<std::array<double, 3>, 3>> Element::globalStress(int point) const {
    (void)point;
    return std::nullopt;
}

double Element::getTimeInc() const {



    return 0;
}

const ElementDofLayout& Element::massInputs(const Material*& mat) const {
    const Section* sec;

    if (!part_ || !part_->model() || !part_->model()->dofManager().ready()) {
        throw std::runtime_error("element mass requires an assembled DOF layout");
    }

    try {
        sec = section();
        mat = nullptr;
        if (sec) {
            mat = sec->material();
            if (!sec->materialName().empty() && !mat) {
                throw std::runtime_error("unresolved material '" + sec->materialName() + "'");
            }
        }
        if (!integrationPointsValid() ||
            (mat && numGaussPoints() > 0 && integrationPoints().empty())) {
            throw std::runtime_error("missing or invalid material points");
        }
        return part_->model()->dofManager().layout(*this);
    } catch (const std::exception& error) {
        failMass(error.what());
    }
}

std::unique_ptr<Element> Element::makeChild(int, const std::vector<int>&) const {
    throw std::logic_error("adaptive child creation unavailable for " + type());
}

void Element::mapNode(Node&, const std::vector<Node*>&) const {
    throw std::logic_error("adaptive node mapping unavailable for " + type());
}

void Element::mapRefine(const Element&) {
    throw std::logic_error("refinement state mapping unavailable for " + type());
}

void Element::mapCoarsen(const std::vector<const Element*>&) {
    throw std::logic_error("coarsening state mapping unavailable for " + type());
}

void Element::ComputeMass() const {
    if (!meshActive()) return;
    auto mass = massTerms();
    for (double& value : mass) value *= massScale_;
    addNodalMass(part_->model()->dofManager().layout(*this), mass);
}

double Element::rawTimeInc(const Step&, const TimeControl&) const {
    throw std::logic_error("mass scaling unavailable for " + type());
}

std::vector<double> Element::massTerms() const {
    rejectMass();
}

std::array<double,8> Element::heatLoad(const HeatLoad&) const {
    throw std::logic_error("heat load unavailable for " + type());
}

HeatTerms Element::heatTerms() const {
    throw std::logic_error("thermal integration unavailable for " + type());
}

void Element::addNodalMass(const ElementDofLayout& layout, const std::vector<double>& mass) const {
    std::size_t nDof;
    const ElementDofEntry* entry;
    Node* nd;

    nDof = mass.size();
    if (nDof != layout.entries.size()) {
        throw std::runtime_error("mass size does not match the element DOF layout");
    }
    for (std::size_t i = 0; i < nDof; ++i) {
        entry = &layout.entries[i];
        nd = nodes_[entry->nodeIndex];
        if (entry->component == Node::kDofTemperature && mass[i] == 0.) continue;
        nd->addDofMass(entry->component, mass[i]);
    }
}

void Element::failMass(const char* msg) const {
    throw std::runtime_error("Part '" + part_->name() + "', element " +
                             std::to_string(getId()) + " (" + type() + "): " + msg);
}

void Element::rejectMass() const {
    const Material* mat;
    std::string msg;

    massInputs(mat);
    msg = "explicit mass is unavailable for element type " + type();
    failMass(msg.c_str());
}

Element::Element(int id, std::string type, const std::vector<int>& nodeIds,
                 int dimension, Category category, int vtkType,
                 int numGaussPoints, bool reducedIntegration)
    : id_(id), type_(std::move(type)), nodeIds_(nodeIds),
      dimension_(dimension), category_(category), vtkType_(vtkType),
      rulePointCount_(numGaussPoints), reducedIntegration_(reducedIntegration) {
    const std::string t = type_;
    // 几何形状只由单元拓扑决定；按“一维 -> 二维 -> 三维”顺序匹配，
    // 避免同一类型被前面的分支抢先命中（如 COH3D6 是楔形而非三角形）。
    if (t == "MASS" || t == "ROTARYI" || t == "SPRING1" ||
        (t == "CONN3D2" && nodeIds_.size() == 1))
        geometryShape_ = GeometryShape::Vertex1;
    else if (t == "T2D2" || t == "T3D2" || t == "B21" || t == "B31" ||
             t == "SPRING1" || t == "SPRING2" || t == "SPRINGA" ||
             t == "CONN3D2") geometryShape_ = GeometryShape::Line2;
    else if (t == "T2D3" || t == "T3D3" || t == "B22" || t == "B32" || t == "B33") geometryShape_ = GeometryShape::Line3;
    else if (t == "CPS3" || t == "CPE3" || t == "CAX3" || t == "S3" ||
             t == "S3T" || t == "S3RT" ||
             t == "R3D3") geometryShape_ = GeometryShape::Triangle3;
    else if (t == "CPS6" || t == "CPE6" || t == "CAX6" || t == "S6" ||
             t == "COH2D6") geometryShape_ = GeometryShape::Triangle6;
    else if (t == "CPS4" || t == "CPE4" || t == "CAX4" ||
             t == "S4" || t == "S4R" || t == "S4T" || t == "S4RT" ||
             t == "COH2D4" || t == "R3D4") geometryShape_ = GeometryShape::Quad4;
    else if (t == "CPS8" || t == "CPE8" || t == "CAX8" ||
             t == "S8" || t == "S8R" || t == "S8RT") geometryShape_ = GeometryShape::Quad8;
    else if (t == "C3D4" || t == "C3D4T") geometryShape_ = GeometryShape::Tetra4;
    else if (t == "C3D10") geometryShape_ = GeometryShape::Tetra10;
    else if (t == "C3D8" || t == "C3D8R" || t == "C3D8RT") geometryShape_ = GeometryShape::Hex8;
    else if (t == "C3D20" || t == "C3D20R") geometryShape_ = GeometryShape::Hex20;
    else if (t == "C3D6" || t == "COH3D6") geometryShape_ = GeometryShape::Wedge6;
    else if (t == "C3D15" || t == "C3D15R" || t == "COH3D15") geometryShape_ = GeometryShape::Wedge15;
    else if (t == "C3D5") geometryShape_ = GeometryShape::Pyramid5;
    else if (t == "COH3D8" || t == "GK3D8") geometryShape_ = GeometryShape::Hex8;
}

const char* Element::geometryShapeName() const {
    switch (geometryShape_) {
    case GeometryShape::Vertex1: return "VERTEX1";
    case GeometryShape::Line2: return "LINE2"; case GeometryShape::Line3: return "LINE3";
    case GeometryShape::Triangle3: return "TRIANGLE3"; case GeometryShape::Triangle6: return "TRIANGLE6";
    case GeometryShape::Quad4: return "QUAD4"; case GeometryShape::Quad8: return "QUAD8";
    case GeometryShape::Quad9: return "QUAD9"; case GeometryShape::Tetra4: return "TETRA4";
    case GeometryShape::Tetra10: return "TETRA10"; case GeometryShape::Hex8: return "HEX8";
    case GeometryShape::Hex20: return "HEX20"; case GeometryShape::Wedge6: return "WEDGE6";
    case GeometryShape::Wedge15: return "WEDGE15"; case GeometryShape::Pyramid5: return "PYRAMID5";
    default: return "UNKNOWN";
    }
}

Element::~Element() {
    clearIntegrationPoints();
}

void Element::clearIntegrationPoints() {
    for (MaterialPointState* p : integrationPoints_) delete p;
    integrationPoints_.clear();
}

bool Element::integrationPointsValid() const {
    for (std::size_t g = 0; g < integrationPoints_.size(); ++g) {
        const MaterialPointState* point = integrationPoints_[g];
        if (!point || !point->bindingMatches(this, static_cast<int>(g)) || !point->material())
            return false;
    }
    return true;
}

std::optional<ElementDofLayout> Element::dofLayout() const {
    // 按单元每个局部节点所使用的自由度组合分类。
    // 这些分类描述的是节点自由度分量，不是单元的几何维数或自由度总数。
    enum class Components {
        Plane,      // 每个局部节点使用 Ux、Uy
        Space,      // 每个局部节点使用 Ux、Uy、Uz
        PlaneBeam,  // 每个局部节点使用 Ux、Uy、Rz
        SpaceFrame, // 每个局部节点使用 Ux、Uy、Uz、Rx、Ry、Rz
        Rotation,   // 每个局部节点使用 Rx、Ry、Rz
        Temperature,       // 仅温度 DOF 11
        PlaneTemperature,  // 平面位移 DOF 1、2 + 温度 DOF 11
        SpaceTemperature,  // 三维位移 DOF 1、2、3 + 温度 DOF 11
        SpacePorePressure, // 三维位移 DOF 1、2、3 + 孔隙压力 DOF 8
        AcousticPressure,  // 仅声压 DOF 8
        StructuralTemperature, // 结构机械 DOF + 由截面确定的厚度温度 DOF
        StructuralTemperatureCornerOnly // 同上，但温度 DOF 只在角点节点激活
    };

    // 每种单元类型对应的节点数，以及该单元每个节点采用的自由度组合。
    struct LayoutSpec { int nodeCount; Components components; };

    // 缩短后续布局表和 switch 中的枚举名称。
    using C = Components;

    // 以单元类型为键，登记其预期节点数和每节点自由度组合。
    static const std::unordered_map<std::string, LayoutSpec> layouts{
        {"CPS3", {3, C::Plane}}, {"CPS4", {4, C::Plane}}, {"CPS4R", {4, C::Plane}},
        {"CPS6", {6, C::Plane}}, {"CPS8", {8, C::Plane}}, {"CPS8R", {8, C::Plane}},
        {"CPE3", {3, C::Plane}}, {"CPE4", {4, C::Plane}}, {"CPE4R", {4, C::Plane}},
        {"CPE6", {6, C::Plane}}, {"CPE8", {8, C::Plane}}, {"CPE8R", {8, C::Plane}},
        {"CAX3", {3, C::Plane}}, {"CAX4", {4, C::Plane}}, {"CAX4R", {4, C::Plane}},
        {"CAX6", {6, C::Plane}}, {"CAX8", {8, C::Plane}}, {"CAX8R", {8, C::Plane}},
        {"C3D4", {4, C::Space}}, {"C3D5", {5, C::Space}}, {"C3D6", {6, C::Space}},
        {"C3D8", {8, C::Space}}, {"C3D8R", {8, C::Space}}, {"C3D8I", {8, C::Space}},
        {"C3D10", {10, C::Space}}, {"C3D10M", {10, C::Space}}, {"C3D15", {15, C::Space}},
        {"C3D20", {20, C::Space}}, {"C3D20R", {20, C::Space}},
        // EC3D8R is an 8-node Eulerian solid with translational DOFs 1, 2, 3.
        {"EC3D8R", {8, C::Space}},
        {"T2D2", {2, C::Plane}}, {"T2D3", {3, C::Plane}},
        {"T3D2", {2, C::Space}}, {"T3D3", {3, C::Space}},
        {"B21", {2, C::PlaneBeam}}, {"B22", {3, C::PlaneBeam}},
        {"B31", {2, C::SpaceFrame}}, {"B32", {3, C::SpaceFrame}}, {"B33", {2, C::SpaceFrame}},
        {"S3", {3, C::SpaceFrame}}, {"S3R", {3, C::SpaceFrame}},
        {"S4", {4, C::SpaceFrame}}, {"S4R", {4, C::SpaceFrame}}, {"S8R", {8, C::SpaceFrame}},
        {"S3T", {3, C::StructuralTemperature}}, {"S3RT", {3, C::StructuralTemperature}},
        {"S4T", {4, C::StructuralTemperature}}, {"S4RT", {4, C::StructuralTemperature}},
        {"S8RT", {8, C::StructuralTemperatureCornerOnly}},
        // Abaqus surface facets have translational DOFs 1, 2, 3 (no nodal rotations).
        {"SFM3D3", {3, C::Space}}, {"SFM3D4", {4, C::Space}}, {"SFM3D4R", {4, C::Space}},
        {"SFM3D6", {6, C::Space}}, {"SFM3D8", {8, C::Space}}, {"SFM3D8R", {8, C::Space}},
        {"COH2D4", {4, C::Plane}}, {"COH2D6", {6, C::Plane}},
        {"COH3D6", {6, C::Space}}, {"COH3D8", {8, C::Space}},
        {"GK3D2", {2, C::Space}}, {"GK3D6", {6, C::Space}}, {"GK3D8", {8, C::Space}},
        {"GK3D12M", {12, C::Space}}, {"GK3D18", {18, C::Space}},
        {"MASS", {1, C::Space}}, {"ROTARYI", {1, C::Rotation}},
        {"SPRINGA", {2, C::Space}},
        // 当前接入自由度映射的部分热、孔压、声学单元；单元物理求解仍需各自实现。
        {"DC1D2", {2, C::Temperature}}, {"DC2D4", {4, C::Temperature}},
        {"CAX4RT", {4, C::PlaneTemperature}}, {"C3D8T", {8, C::SpaceTemperature}},
        {"C3D8RT", {8, C::SpaceTemperature}}, {"C3D4T", {4, C::SpaceTemperature}},
        {"C3D8P", {8, C::SpacePorePressure}},
        {"AC1D2", {2, C::AcousticPressure}}, {"AC3D8", {8, C::AcousticPressure}},
        {"ACIN3D8", {8, C::AcousticPressure}},
    };
    const auto spec = layouts.find(type());
    if (spec == layouts.end() || spec->second.nodeCount != numNodes()) return std::nullopt;

    if (type() == "S3T" || type() == "S3RT" || type() == "S4T" ||
        type() == "S4RT" || type() == "S8RT")
        return std::nullopt;

    const auto count = static_cast<std::size_t>(numNodes());
    using N = Node;
    switch (spec->second.components) {
        case C::Plane: return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy});
        case C::Space: return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy, N::kDofUz});
        case C::PlaneBeam: return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy, N::kDofRz});
        case C::SpaceFrame: return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy, N::kDofUz,
                                                                     N::kDofRx, N::kDofRy, N::kDofRz});
        case C::Rotation: return ElementDofLayout::uniform(count, {N::kDofRx, N::kDofRy, N::kDofRz});
        case C::Temperature: return ElementDofLayout::uniform(count, {N::kDofTemperature});
        case C::PlaneTemperature:
            return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy, N::kDofTemperature});
        case C::SpaceTemperature:
            return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy, N::kDofUz,
                                                       N::kDofTemperature});
        case C::SpacePorePressure:
            return ElementDofLayout::uniform(count, {N::kDofUx, N::kDofUy, N::kDofUz,
                                                       N::kDofPressure});
        case C::AcousticPressure: return ElementDofLayout::uniform(count, {N::kDofPressure});
        // 这两类必须经过下面的截面感知重载生成完整布局。
        case C::StructuralTemperature:
        case C::StructuralTemperatureCornerOnly:
            return std::nullopt;
    }
    return std::nullopt;
}

std::optional<ElementDofLayout> Element::dofLayout(const Section* section) const {
    // 优先使用只依赖单元类型和节点数的基础布局。
    const auto baseLayout = dofLayout();
    if (baseLayout) return baseLayout;

    // 当前登记的热—结构壳单元需要截面信息来确定厚度方向温度自由度。
    const bool structTemp = type() == "S3T" || type() == "S3RT" ||
                                       type() == "S4T" || type() == "S4RT" ||
                                       type() == "S8RT";
    if (!structTemp) return std::nullopt;

    // 防止单元名称与实际连接节点数不一致时生成错误的局部布局。
    const int nExpNodes = type() == "S3T" || type() == "S3RT" ? 3 :
                                  type() == "S4T" || type() == "S4RT" ? 4 : 8;
    if (numNodes() != nExpNodes) return std::nullopt;

    // 温度自由度数量由壳截面的厚度方向积分点数决定，而不是固定为一个温度 DOF。
    if (!section)
        throw std::runtime_error("Thermally coupled structural element " + type() +
                             " requires a section defining temperature DOFs");

    int nTemp = 0;
    try {
        const auto nSecTemp = section->sectionTemperatureDofCount();
        if (!nSecTemp)
            throw std::logic_error("section does not define thickness temperature DOFs");
        nTemp = *nSecTemp;
    } catch (const std::exception& error) {
        throw std::runtime_error("Thermally coupled structural element " + type() +
                             " has an invalid thermal section: " + error.what());
    }

    // S8RT 的机械自由度覆盖全部节点，但温度自由度只在前四个角点激活；
    // S3T、S3RT、S4T、S4RT 的温度自由度则覆盖所有节点。
    const std::size_t nodeCount = static_cast<std::size_t>(numNodes());
    // S8RT 的截面温度自由度只分配给角节点。
    const bool cornerOnly = type() == "S8RT";
    const std::size_t nTempNodes =
        cornerOnly ? std::size_t{4} : nodeCount;

    // 按局部节点顺序组织单元向量：先放该节点的机械分量，再放其厚度温度分量。
    ElementDofLayout layout;
    layout.entries.reserve(nodeCount * Node::kNDof +
                           nTempNodes * static_cast<std::size_t>(nTemp));
    for (std::size_t localNode = 0; localNode < nodeCount; ++localNode) {
        for (int component = 0; component < Node::kNDof; ++component)
            layout.entries.push_back({localNode, component});

        if (localNode >= nTempNodes) continue;
        for (int point = 0; point < nTemp; ++point)
            layout.entries.push_back({localNode, Node::kDofTemperature + point});
    }
    return layout;
}

const char* Element::categoryName(Category category) {
    switch (category) {
    case Category::Solid: return "Solid";
    case Category::Structural: return "Structural";
    case Category::Shell: return "Shell";
    case Category::Beam: return "Beam";
    case Category::Cohesive: return "Cohesive";
    case Category::Connector: return "Connector";
    case Category::Mass: return "Mass";
    case Category::RotaryInertia: return "Rotary Inertia";
    case Category::Spring: return "Spring";
    case Category::Rigid: return "Rigid";
    case Category::Thermal: return "Thermal";
    case Category::Acoustic: return "Acoustic";
    case Category::Electromagnetic: return "Electromagnetic";
    case Category::Coupled: return "Coupled";
    case Category::Gasket: return "Gasket";
    case Category::Surface: return "Surface";
    case Category::Unknown: return "Unknown";
    case Category::Count: break;
    }
    return "Unknown";
}

std::vector<MaterialPointState*>& Element::allocateIntegrationPoints(const Material& mat) {
    const size_t count = rulePointCount_ > 0 ? static_cast<size_t>(rulePointCount_) : size_t{0};
    return allocateIntegrationPoints(mat, count);
}

std::vector<MaterialPointState*>& Element::allocateIntegrationPoints(const Material& mat, std::size_t count) {
    clearIntegrationPoints();
    integrationPoints_.reserve(count);
    try {
        for (size_t g = 0; g < count; ++g) {
            // 状态类型由材料的多态工厂决定（弹性材料返回 ElasticMaterialPointState）
            auto state = mat.createPointState();
            if (!state) throw std::runtime_error("material returned a null integration point state");
            state->setHistorySize(mat.historySize());
            state->setMaterial(&mat);
            state->setOwner(this, static_cast<int>(g));
            integrationPoints_.push_back(state.get());
            state.release();
        }
    } catch (...) {
        clearIntegrationPoints();
        throw;
    }
    return integrationPoints_;
}

void Element::getIntForce(const Step& /*step*/, TimeControl* clock) const {
    if (!clock) throw std::runtime_error("internal force requires a time controller");
    if (!part_ || !part_->model() || !part_->model()->dofManager().ready()) {
        throw std::runtime_error("internal force requires an assembled DOF layout");
    }
    const ElementDofLayout& layout = part_->model()->dofManager().layout(*this);
    const std::size_t count = layout.entries.size();

    // 2.i 按单元局部自由度顺序收集位移、整步速度和半步速度。
    std::vector<double> disp;
    std::vector<double> vel;
    std::vector<double> halfVel;
    disp.reserve(count);
    vel.reserve(count);
    halfVel.reserve(count);
    for (const ElementDofEntry& entry : layout.entries) {
        const Node& node = *nodes_[entry.nodeIndex];
        const int comp = entry.component;
        const Node::DofMotion motion = node.Motion(comp);
        disp.push_back(motion.disp);
        vel.push_back(node.dofVel(comp));
        halfVel.push_back(motion.halfVel);
    }

    // 2.ii 单元等效内力和阻尼力按局部自由度排列，分别清零。
    std::vector<double> intForce(count, 0.0);
    std::vector<double> dampForce(count, 0.0);

    // 2.iii 遍历材料积分点。初始应力也参与积分。
    for (MaterialPointState* point : integrationPoints()) {
        if (!point) throw std::runtime_error("invalid committed integration point");

        // 预留：由节点运动计算变形度量 D、F 和 E。
        // 预留：在单元自己的积分点上更新应变、应力和材料历史变量。
        // 预留：计算 B 和积分测度，将 Bᵀσ w |J| 累加到等效内力。
        // 预留：读取 step.bulkViscosity()，由半步速度计算变形率。
        // 按单元公式积分人工黏性贡献，将等效阻尼力或力矩累加到 dampForce。
    }

    // 积分完成后，分别将内力和阻尼力累加到节点的对应自由度。
    for (std::size_t i = 0; i < count; ++i) {
        const ElementDofEntry& entry = layout.entries[i];
        Node& node = *nodes_[entry.nodeIndex];
        node.addIntForce(entry.component, intForce[i]);
        node.addDampForce(entry.component, dampForce[i]);
    }
}

void Element::getExtForce(const DistributedLoad&, const std::string&, double, bool) const {
    throw std::runtime_error("distributed load is unavailable for element type " + type());
}

std::string Element::dimensionLabel() const {
    switch (dimension()) {
        case 1: return "1D";
        case 2: return "2D";
        case 3: return "3D";
        default: return "?D";
    }
}

namespace {
std::string upper(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

// VTK cell type 常量（vtkCellType.h）
enum VtkType {
    VTK_VERTEX = 1, VTK_LINE = 3, VTK_TRIANGLE = 5, VTK_POLYGON = 7, VTK_QUAD = 9,
    VTK_TETRA = 10, VTK_HEXAHEDRON = 12, VTK_WEDGE = 13, VTK_PYRAMID = 14,
    VTK_QUADRATIC_EDGE = 21, VTK_QUADRATIC_TRIANGLE = 22, VTK_QUADRATIC_QUAD = 23,
    VTK_QUADRATIC_TETRA = 24, VTK_QUADRATIC_HEXAHEDRON = 25
};

// 依据 Abaqus 类型族 + 节点数推断：维度、类别、VTK 类型、默认高斯点数
struct Spec {
    int dimension;
    Element::Category category;
    int vtkType;
    int numGauss;
};

Spec specFor(const std::string& t, int nn) {
    // ---- Eulerian/surface facets SFM* ----
    if (t.rfind("SFM", 0) == 0) {
        if (nn == 3) return {2, Element::Category::Surface, VTK_TRIANGLE, 1};
        return {2, Element::Category::Surface, VTK_QUAD, 1};
    }
    // ---- 壳单元 family S* ----
    if (!t.empty() && t[0] == 'S' && (t.size() == 2 || t[1] == '3' || t[1] == '4' || t[1] == '8' || t[1] == '6' || t[1] == '9')) {
        if (t.rfind("S4R", 0) == 0 || t.rfind("S4", 0) == 0)
            return {2, Element::Category::Shell, VTK_QUAD, nn == 8 ? 4 : (nn == 4 ? 4 : 1)};
        if (t.rfind("S3", 0) == 0)
            return {2, Element::Category::Shell, VTK_TRIANGLE, nn == 6 ? 3 : 1};
        if (t.rfind("S8R", 0) == 0 || t.rfind("S8", 0) == 0)
            return {2, Element::Category::Shell, VTK_QUADRATIC_QUAD, 4};
        if (t.rfind("S6", 0) == 0)
            return {2, Element::Category::Shell, VTK_QUADRATIC_TRIANGLE, 3};
        return {2, Element::Category::Shell, nn == 3 ? VTK_TRIANGLE : (nn == 4 ? VTK_QUAD : VTK_POLYGON), 1};
    }
    // ---- 平面实体 CPS/CPE/CPSG/CPEG ----
    if (t.rfind("CPS", 0) == 0 || t.rfind("CPE", 0) == 0) {
        if (nn == 3) return {2, Element::Category::Solid, VTK_TRIANGLE, 1};
        if (nn == 6) return {2, Element::Category::Solid, VTK_QUADRATIC_TRIANGLE, 3};
        if (nn == 8) return {2, Element::Category::Solid, VTK_QUADRATIC_QUAD, 4};
        return {2, Element::Category::Solid, VTK_QUAD, 4};
    }
    // ---- 三维实体 C3D* ----
    if (t.rfind("C3D", 0) == 0) {
        if (nn == 4) return {3, Element::Category::Solid, VTK_TETRA, 1};
        if (nn == 6) return {3, Element::Category::Solid, VTK_WEDGE, 2};
        if (nn == 5) return {3, Element::Category::Solid, VTK_PYRAMID, 2};
        if (nn == 10) return {3, Element::Category::Solid, VTK_QUADRATIC_TETRA, 4};
        if (nn == 20) return {3, Element::Category::Solid, VTK_QUADRATIC_HEXAHEDRON, 8};
        if (nn == 8) return {3, Element::Category::Solid, VTK_HEXAHEDRON, 8};
        return {3, Element::Category::Solid, VTK_POLYGON, 1};
    }
    // ---- 梁 B31/B32/B33 ----
    if (!t.empty() && t[0] == 'B' && t.size() >= 2 && std::isdigit(static_cast<unsigned char>(t[1]))) {
        if (nn == 2) return {1, Element::Category::Beam, VTK_LINE, 2};
        if (nn == 3) return {1, Element::Category::Beam, VTK_QUADRATIC_EDGE, 3};
        return {1, Element::Category::Beam, VTK_LINE, 2};
    }
    // ---- 桁架 T2D2/T3D2 ----
    if (!t.empty() && t[0] == 'T') {
        return {1, Element::Category::Structural, VTK_LINE, 1};
    }
    // ---- 内聚单元 COH2D4/COH3D8 ----
    if (t.rfind("COH", 0) == 0) {
        // 内聚单元的 VTK 类型必须与几何形状一致：4 节点面 -> 四边形、
        // 8 节点砖块 -> 六面体、6 节点 -> 楔形（COH2D6 由显式分支处理）。
        if (nn == 4) return {2, Element::Category::Cohesive, VTK_QUAD, 1};
        if (nn == 8) return {3, Element::Category::Cohesive, VTK_HEXAHEDRON, 1};
        if (nn == 6) return {3, Element::Category::Cohesive, VTK_WEDGE, 1};
        return {2, Element::Category::Cohesive, VTK_POLYGON, 1};
    }
    // ---- 兜底：按节点数推断 ----
    int dim = (nn <= 2) ? 1 : (nn <= 4 ? 2 : 3);
    int vtk = (nn == 1) ? VTK_VERTEX : (nn == 2) ? VTK_LINE
            : (nn == 3) ? VTK_TRIANGLE : (nn == 4) ? VTK_QUAD
            : (nn == 8) ? VTK_HEXAHEDRON : VTK_POLYGON;
    return {dim, Element::Category::Unknown, vtk, 1};
}
} // namespace

ElementNodeCount connectivityNodeCount(const std::string& type) {
    static const std::unordered_map<std::string, ElementNodeCount> counts{
        {"MASS", {1, 1}}, {"ROTARYI", {1, 1}}, {"SPRING1", {1, 1}},
        {"CONN3D2", {1, 2}}, {"SPRING2", {2, 2}}, {"SPRINGA", {2, 2}},
        {"B21", {2, 2}}, {"B22", {3, 3}}, {"B31", {2, 3}},
        {"B32", {3, 4}}, {"B33", {2, 3}},
        {"T2D2", {2, 2}}, {"T3D2", {2, 2}}, {"T2D3", {3, 3}}, {"T3D3", {3, 3}},
        {"CPS3", {3, 3}}, {"CPS4", {4, 4}}, {"CPS4R", {4, 4}}, {"CPS6", {6, 6}},
        {"CPS8", {8, 8}}, {"CPS8R", {8, 8}},
        {"CPE3", {3, 3}}, {"CPE4", {4, 4}}, {"CPE4H", {4, 4}}, {"CPE4R", {4, 4}},
        {"CPE6", {6, 6}}, {"CPE8", {8, 8}}, {"CPE8R", {8, 8}},
        {"CAX3", {3, 3}}, {"CAX4", {4, 4}}, {"CAX4R", {4, 4}}, {"CAX4RT", {4, 4}},
        {"CAX6", {6, 6}}, {"CAX8", {8, 8}}, {"CAX8R", {8, 8}},
        {"C3D4", {4, 4}}, {"C3D4E", {4, 4}}, {"C3D5", {5, 5}}, {"C3D6", {6, 6}},
        {"C3D8", {8, 8}}, {"C3D8R", {8, 8}}, {"C3D8RT", {8, 8}}, {"C3D4T", {4, 4}}, {"C3D8T", {8, 8}}, {"C3D8P", {8, 8}},
        {"C3D10", {10, 10}}, {"C3D10H", {10, 10}}, {"C3D15", {15, 15}}, {"C3D15R", {15, 15}},
        {"C3D20", {20, 20}}, {"C3D20R", {20, 20}},
        {"S3", {3, 3}}, {"S3R", {3, 3}}, {"S3T", {3, 3}}, {"S3RT", {3, 3}},
        {"S4", {4, 4}}, {"S4R", {4, 4}}, {"S4T", {4, 4}}, {"S4RT", {4, 4}},
        {"S6", {6, 6}}, {"S8", {8, 8}}, {"S8R", {8, 8}}, {"S9", {9, 9}},
        {"S8RT", {8, 8}},
        {"R3D3", {3, 3}}, {"R3D4", {4, 4}},
        {"COH2D4", {4, 4}}, {"COH2D6", {6, 6}}, {"COH3D6", {6, 6}},
        {"COH3D8", {8, 8}}, {"COH3D15", {15, 15}},
        {"GK3D2", {2, 2}}, {"GK3D6", {6, 6}}, {"GK3D6N", {6, 6}}, {"GK3D8", {8, 8}},
        {"GK3D8N", {8, 8}}, {"GK3D12M", {12, 12}}, {"GK3D12MN", {12, 12}},
        {"GK3D18", {18, 18}}, {"GK3D18N", {18, 18}}, {"GK3D6T", {6, 6}}, {"GK3D6TN", {6, 6}},
        {"GK3D8T", {8, 8}}, {"GK3D8TN", {8, 8}}, {"GKPE4", {4, 4}}, {"GKPE6", {6, 6}},
        {"GKPS4", {4, 4}}, {"GKPS4N", {4, 4}}, {"GKPS6", {6, 6}}, {"GKPS6N", {6, 6}},
        {"AC1D2", {2, 2}}, {"AC3D8", {8, 8}}, {"ACIN3D8", {8, 8}},
        {"DC1D2", {2, 2}}, {"DC2D4", {4, 4}}, {"EMC2D3", {3, 3}},
        {"EMC3D8", {8, 8}}, {"EC3D8R", {8, 8}},
    };
    const auto found = counts.find(type);
    return found != counts.end() ? found->second : ElementNodeCount{1, 0};
}

std::unique_ptr<Element> createElementByType(const std::string& type, int id,
                                              const std::vector<int>& nodeIds) {
    const std::string t = upper(type);
    const int nn = static_cast<int>(nodeIds.size());
    const auto count = connectivityNodeCount(t);
    if (!count.allows(nn)) {
        // 保留输入单元供拓扑诊断，避免派生类用不完整的连接关系初始化。
        const Spec sp = specFor(t, count.minimum);
        return std::make_unique<GenericElement>(id, t, nodeIds, sp.dimension, sp.category,
                                                sp.vtkType, sp.numGauss);
    }
    // Abaqus S4 与 S4R 是不同积分形式；共用实现类，但保留各自类型和积分方案。
    if (t == "S4R" && nn == 4)
        return std::make_unique<S4R>(id, nodeIds, t, true);  // 1 点缩减积分
    if (t == "S4" && nn == 4)
        return std::make_unique<S4>(id, nodeIds);            // 独立的全积分壳单元实现
    if ((t == "S3T" && nn == 3) || (t == "S3RT" && nn == 3) ||
        (t == "S4T" && nn == 4) || (t == "S4RT" && nn == 4) ||
        (t == "S8RT" && nn == 8)) {
        const Spec spec = specFor(t, nn);
        const bool reduced = t == "S4RT" || t == "S8RT";
        const int nPlanePts = t == "S4RT" ? 1 : spec.numGauss;
        return std::make_unique<ShellElement>(id, t, nodeIds, spec.vtkType,
                                               nPlanePts, reduced);
    }
    if (t == "CPS4" && nn == 4)
        return std::make_unique<CPS4>(id, nodeIds);
    if (t == "CPE4" && nn == 4)
        return std::make_unique<CPE4>(id, nodeIds);
    if (t == "C3D4T" && nn == 4) return std::make_unique<C3D4T>(id, nodeIds);
    if (t == "C3D8RT" && nn == 8) return std::make_unique<C3D8RT>(id, nodeIds);
    if (t == "C3D4" && nn == 4) return std::make_unique<C3D4>(id, nodeIds);
    if (t == "C3D5" && nn == 5) return std::make_unique<C3D5>(id, nodeIds);
    if (t == "C3D6" && nn == 6) return std::make_unique<C3D6>(id, nodeIds);
    if (t == "C3D8" && nn == 8) return std::make_unique<C3D8>(id, nodeIds);
    if (t == "C3D8R" && nn == 8) return std::make_unique<C3D8R>(id, nodeIds);
    if (t == "C3D10" && nn == 10) return std::make_unique<C3D10>(id, nodeIds);
    if (t == "C3D20" && nn == 20) return std::make_unique<C3D20>(id, nodeIds);
    if (t == "C3D20R" && nn == 20) return std::make_unique<C3D20R>(id, nodeIds);
    if (t == "CPS3" && nn == 3) return std::make_unique<CPS3>(id, nodeIds);
    if (t == "CPS6" && nn == 6) return std::make_unique<CPS6>(id, nodeIds);
    if (t == "CPS8" && nn == 8) return std::make_unique<CPS8>(id, nodeIds);
    if (t == "CPE3" && nn == 3) return std::make_unique<CPE3>(id, nodeIds);
    if (t == "CPE6" && nn == 6) return std::make_unique<CPE6>(id, nodeIds);
    if (t == "CPE8" && nn == 8) return std::make_unique<CPE8>(id, nodeIds);
    if (t == "CAX3" && nn == 3) return std::make_unique<CAX3>(id, nodeIds);
    if (t == "CAX4" && nn == 4) return std::make_unique<CAX4>(id, nodeIds);
    if (t == "CAX6" && nn == 6) return std::make_unique<CAX6>(id, nodeIds);
    if (t == "CAX8" && nn == 8) return std::make_unique<CAX8>(id, nodeIds);
    if (t == "T2D2" && nn == 2) return std::make_unique<T2D2>(id, nodeIds);
    if (t == "T2D3" && nn == 3) return std::make_unique<T2D3>(id, nodeIds);
    if (t == "T3D2" && nn == 2) return std::make_unique<T3D2>(id, nodeIds);
    if (t == "T3D3" && nn == 3) return std::make_unique<T3D3>(id, nodeIds);
    if (t == "S3" && nn == 3) return std::make_unique<S3>(id, nodeIds);
    if (t == "S3R" && nn == 3) return std::make_unique<S3R>(id, nodeIds);
    if (t == "S6" && nn == 6) return std::make_unique<S6>(id, nodeIds);
    if (t == "S8" && nn == 8) return std::make_unique<S8>(id, nodeIds);
    if (t == "S8R" && nn == 8) return std::make_unique<S8R>(id, nodeIds);
    if (t == "B21" && nn == 2) return std::make_unique<B21>(id, nodeIds);
    if (t == "B22" && nn == 3) return std::make_unique<B22>(id, nodeIds);
    if (t == "B31" && nn == 2) return std::make_unique<B31>(id, nodeIds);
    if (t == "B32" && nn == 3) return std::make_unique<B32>(id, nodeIds);
    if (t == "B33" && nn == 3) return std::make_unique<B33>(id, nodeIds);
    if (t == "COH2D4" && nn == 4) return std::make_unique<COH2D4>(id, nodeIds);
    if (t == "COH2D6" && nn == 6) return std::make_unique<COH2D6>(id, nodeIds);
    if (t == "COH3D6" && nn == 6) return std::make_unique<COH3D6>(id, nodeIds);
    if (t == "COH3D8" && nn == 8) return std::make_unique<COH3D8>(id, nodeIds);
    if (t == "CONN3D2" && nn == 2) return std::make_unique<CONN3D2>(id, nodeIds);
    if (t == "MASS" && nn == 1) return std::make_unique<MASS>(id, nodeIds);
    if (t == "ROTARYI" && nn == 1) return std::make_unique<ROTARYI>(id, nodeIds);
    if (t == "SPRING1" && nn == 1) return std::make_unique<SPRING1>(id, nodeIds);
    if (t == "SPRING2" && nn == 2) return std::make_unique<SPRING2>(id, nodeIds);
    if (t == "SPRINGA" && nn == 2) return std::make_unique<SPRINGA>(id, nodeIds);
    if (t == "R3D3" && nn == 3) return std::make_unique<R3D3>(id, nodeIds);
    if (t == "R3D4" && nn == 4) return std::make_unique<R3D4>(id, nodeIds);
    if (t == "GK3D8" && nn == 8) return std::make_unique<GK3D8>(id, nodeIds);
    if (t == "GK3D2") return std::make_unique<GK3D2>(id, nodeIds);
    if (t == "GK3D6") return std::make_unique<GK3D6>(id, nodeIds);
    if (t == "GK3D6N") return std::make_unique<GK3D6N>(id, nodeIds);
    if (t == "GK3D8N") return std::make_unique<GK3D8N>(id, nodeIds);
    if (t == "GK3D12M") return std::make_unique<GK3D12M>(id, nodeIds);
    if (t == "GK3D12MN") return std::make_unique<GK3D12MN>(id, nodeIds);
    if (t == "GK3D18") return std::make_unique<GK3D18>(id, nodeIds);
    if (t == "GK3D18N") return std::make_unique<GK3D18N>(id, nodeIds);
    if (t == "GK3D6T") return std::make_unique<GK3D6T>(id, nodeIds);
    if (t == "GK3D6TN") return std::make_unique<GK3D6TN>(id, nodeIds);
    if (t == "GK3D8T") return std::make_unique<GK3D8T>(id, nodeIds);
    if (t == "GK3D8TN") return std::make_unique<GK3D8TN>(id, nodeIds);
    if (t == "GKPE4") return std::make_unique<GKPE4>(id, nodeIds);
    if (t == "GKPE6") return std::make_unique<GKPE6>(id, nodeIds);
    if (t == "GKPS4") return std::make_unique<GKPS4>(id, nodeIds);
    if (t == "GKPS4N") return std::make_unique<GKPS4N>(id, nodeIds);
    if (t == "GKPS6") return std::make_unique<GKPS6>(id, nodeIds);
    if (t == "GKPS6N") return std::make_unique<GKPS6N>(id, nodeIds);

    if (!t.empty() && t[0] == 'B' && nn >= 2) {
        const Spec sp = specFor(t, nn);
        return std::make_unique<BeamElement>(id, t, nodeIds, sp.vtkType, sp.numGauss);
    }
    if (t == "CONN3D2") return std::make_unique<ConnectorElement>(id, nodeIds);
    if (t == "MASS" || t == "ROTARYI") return std::make_unique<PointMassElement>(id, t, nodeIds);
    if (t.rfind("COH", 0) == 0) {
        const Spec sp = specFor(t, nn);
        return std::make_unique<CohesiveElement>(id, t, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    }
    const Spec sp = specFor(t, nn);
    if (t.rfind("AC", 0) == 0)
        return std::make_unique<AcousticElement>(id, t, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t.rfind("DC", 0) == 0 || t.rfind("DCC", 0) == 0)
        return std::make_unique<ThermalElement>(id, t, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t.rfind("EMC", 0) == 0 || t.rfind("EC", 0) == 0 || t.rfind("FP", 0) == 0)
        return std::make_unique<ElectromagneticElement>(id, t, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t.find('E') != std::string::npos || t.find('T') != std::string::npos ||
        t.find('H') != std::string::npos || t.find('P') != std::string::npos)
        return std::make_unique<CoupledFieldElement>(id, t, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "DC1D2") return std::make_unique<DC1D2>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "DC2D4") return std::make_unique<DC2D4>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "C3D8T") return std::make_unique<C3D8T>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "CAX4RT") return std::make_unique<CAX4RT>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "EMC2D3") return std::make_unique<EMC2D3>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "EMC3D8") return std::make_unique<EMC3D8>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "EC3D8R") return std::make_unique<EC3D8R>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "C3D4E") return std::make_unique<C3D4E>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "C3D8P") return std::make_unique<C3D8P>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "C3D10H") return std::make_unique<C3D10H>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "CPE4H") return std::make_unique<CPE4H>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "AC1D2") return std::make_unique<AC1D2>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "AC3D8") return std::make_unique<AC3D8>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    if (t == "ACIN3D8") return std::make_unique<ACIN3D8>(id, nodeIds, sp.dimension, sp.vtkType, sp.numGauss);
    return std::make_unique<GenericElement>(id, t, nodeIds, sp.dimension, sp.category, sp.vtkType, sp.numGauss);
}
} // namespace DGFEM







