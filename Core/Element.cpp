#include "Element.h"

#include "Node.h"
#include "Material.h"
#include "MaterialPointState.h"
#include "../EngineModle/FEMModel/Element/Solid/CPS4.h"
#include "../EngineModle/FEMModel/Element/Structure/Shell/S4R.h"
#include "../EngineModle/FEMModel/Element/Generic/GenericElement.h"
#include "../EngineModle/FEMModel/Element/Structure/Beam/BeamElement.h"
#include "../EngineModle/FEMModel/Element/SpecialElement/SpecialElement.h"
#include "../EngineModle/FEMModel/Element/SpecialElement/CohesiveElement.h"
#include "../EngineModle/FEMModel/Element/SpecialElement/COH3D8.h"
#include "../EngineModle/FEMModel/Element/Solid/3D/C3D4.h"
#include "../EngineModle/FEMModel/Element/Solid/3D/C3D10.h"
#include "../EngineModle/FEMModel/Element/Structure/Shell/S8R.h"
#include "../EngineModle/FEMModel/Element/Structure/Beam/B33.h"

#include <algorithm>
#include <cctype>
#include <memory>
#include <string>

namespace DGFEM {

Element::Element(int id, std::string type, const std::vector<int>& nodeIds,
                 int dimension, Category category, int vtkType,
                 int numGaussPoints, bool reducedIntegration)
    : id_(id), type_(std::move(type)), nodeIds_(nodeIds),
      dimension_(dimension), category_(category), vtkType_(vtkType),
      numGaussPoints_(numGaussPoints), reducedIntegration_(reducedIntegration) {}

Element::~Element() {
    for (MaterialPointState* p : integrationPoints_) delete p;
}

std::vector<MaterialPointState*>& Element::allocateIntegrationPoints(const Material& mat) {
    const size_t count = numGaussPoints_ > 0 ? static_cast<size_t>(numGaussPoints_) : size_t{0};
    for (MaterialPointState* p : integrationPoints_) delete p;
    integrationPoints_.assign(count, nullptr);
    for (size_t g = 0; g < count; ++g) {
        // 状态类型由材料的多态工厂决定（弹性材料返回 ElasticMaterialPointState）
        std::unique_ptr<MaterialPointState> s = mat.createPointState();
        s->setHistorySize(mat.historySize());
        s->setMaterial(&mat);
        s->setOwner(this, static_cast<int>(g));
        integrationPoints_[g] = s.release();
    }
    return integrationPoints_;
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
        return {nn == 8 ? 3 : 2, Element::Category::Cohesive,
                nn == 4 ? VTK_QUAD : VTK_POLYGON, 1};
    }
    // ---- 兜底：按节点数推断 ----
    int dim = (nn <= 2) ? 1 : (nn <= 4 ? 2 : 3);
    int vtk = (nn == 1) ? VTK_VERTEX : (nn == 2) ? VTK_LINE
            : (nn == 3) ? VTK_TRIANGLE : (nn == 4) ? VTK_QUAD
            : (nn == 8) ? VTK_HEXAHEDRON : VTK_POLYGON;
    return {dim, Element::Category::Unknown, vtk, 1};
}
} // namespace

std::unique_ptr<Element> createElementByType(const std::string& type, int id,
                                              const std::vector<int>& nodeIds) {
    const std::string t = upper(type);
    const int nn = static_cast<int>(nodeIds.size());
    if (nn < 1) return nullptr;

    // 4 节点四边形壳：S4R（缩减积分，中心 1 高斯点）/ S4（2x2 完全积分）
    // 由专门的 S4R 壳单元类承载，而不是 GenericElement 兜底。
    const bool quadShell = (t.rfind("S4R", 0) == 0 || t.rfind("S4", 0) == 0);
    if (quadShell && nn == 4) {
        const bool reduced = (t.rfind("S4R", 0) == 0);
        return std::make_unique<S4R>(id, nodeIds, t, reduced);
    }
    if (t == "C3D4" && nn == 4) return std::make_unique<C3D4>(id, nodeIds);
    if (t == "C3D10" && nn == 10) return std::make_unique<C3D10>(id, nodeIds);
    if (t == "S8R" && nn == 8) return std::make_unique<S8R>(id, nodeIds);
    if (t == "B33" && nn == 3) return std::make_unique<B33>(id, nodeIds);

    // 4 节点平面四边形实体：CPS4/CPE4 用带力学的 Q4
    const bool planeQuad = (t.rfind("CPS4", 0) == 0 || t.rfind("CPE4", 0) == 0);
    if (planeQuad && nn == 4)
        return std::make_unique<CPS4>(id, nodeIds, t);

    if (!t.empty() && t[0] == 'B' && nn >= 2) {
        const Spec sp = specFor(t, nn);
        return std::make_unique<BeamElement>(id, t, nodeIds, sp.vtkType, sp.numGauss);
    }

    if (t == "CONN3D2") return std::make_unique<ConnectorElement>(id, nodeIds);
    if (t == "COH3D8" && nn == 8)
        return std::make_unique<COH3D8>(id, nodeIds);
    if (t.rfind("COH", 0) == 0) {
        const Spec sp = specFor(t, nn);
        return std::make_unique<CohesiveElement>(id, t, nodeIds, sp.dimension,
                                                 sp.vtkType, sp.numGauss);
    }
    if (t == "MASS" || t == "ROTARYI")
        return std::make_unique<PointMassElement>(id, t, nodeIds);

    const Spec sp = specFor(t, nn);
    return std::make_unique<GenericElement>(id, t, nodeIds,
                                            sp.dimension, sp.category, sp.vtkType, sp.numGauss);
}

} // namespace DGFEM
