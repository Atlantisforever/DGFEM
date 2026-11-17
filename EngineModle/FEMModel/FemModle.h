#pragma once

#include "../../Core/Node.h"
#include "../../Core/Element.h"
#include "tool/set/Sets.h"
#include "../../Core/Section.h"
#include "../../Core/Part.h"
#include "../../Core/Assembly.h"
#include "../../Core/Step.h"
#include "../../Core/TimeControl.h"
#include "../../Core/Material.h"
#include "Boundary/BoundaryCondition.h"
#include "Boundary/Load.h"
#include "../../Output/OutputManager.h"

#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

namespace DGFEM {

// Abaqus 风格有限元模型容器（数据与流程合一）。
//
// 层级严格按 Abaqus 组织：FemModle -> Part -> Element -> Node，
// 材料/截面/集合/边界/分析步挂在模型层，Section 通过 elset 关联单元。
// 所有权用 unique_ptr 持有；指针向量为遍历视图；各对象间回程指针表达双向关系。
class FemModle {
public:
    FemModle();
    explicit FemModle(std::string name);

    FemModle(const FemModle&) = delete;
    FemModle& operator=(const FemModle&) = delete;
    ~FemModle() = default;

    const std::string& name() const { return name_; }
    void setName(std::string n) { name_ = std::move(n); }

    // ---------------- 流程 ----------------
    bool loadFromInp(const std::string& path);
    void buildDemoPlate(int nx, int ny, double lx, double ly);
    void run();

    OutputManager& output() { return output_; }
    const OutputManager& output() const { return output_; }

    // ---------------- 节点 ----------------
    Node* addNode(int id, double x, double y, double z = 0.0);
    Node* findNode(int id);
    const Node* findNode(int id) const;
    const std::vector<Node*>& nodes() const { return nodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }

    // ---------------- 单元 ----------------
    void registerElement(Element* elem);
    Element* findElement(int id);
    const Element* findElement(int id) const;
    const std::vector<Element*>& elements() const { return elementPtrs_; }
    int numElements() const { return static_cast<int>(elementPtrs_.size()); }

    // ---------------- Part ----------------
    Part& createPart(const std::string& name);
    Part& defaultPart();
    Part* findPart(const std::string& name);
    const std::vector<Part*>& parts() const { return parts_; }
    int numParts() const { return static_cast<int>(parts_.size()); }

    void elementNodeCoords(const Element& elem, double* out) const;

    // ---------------- 集合 ----------------
    NodeSet& createNodeSet(const std::string& name);
    ElementSet& createElementSet(const std::string& name);
    NodeSet* findNodeSet(const std::string& name);
    ElementSet* findElementSet(const std::string& name);
    const std::map<std::string, NodeSet>& nodeSets() const { return nodeSets_; }
    const std::map<std::string, ElementSet>& elementSets() const { return elemSets_; }

    // ---------------- 材料 / 截面 ----------------
    Material& addMaterial(std::unique_ptr<Material> mat);
    Material* findMaterial(const std::string& name);
    Section& addSection(std::unique_ptr<Section> sec);
    const std::map<std::string, std::unique_ptr<Material>>& materials() const { return materials_; }
    const std::vector<std::unique_ptr<Section>>& sections() const { return sections_; }

    // ---------------- 边界 / 载荷 ----------------
    BoundaryCondition& addBoundaryCondition(std::unique_ptr<BoundaryCondition> bc);
    Load& addLoad(std::unique_ptr<Load> load);
    const std::vector<std::unique_ptr<BoundaryCondition>>& boundaryConditions() const { return bcs_; }
    const std::vector<std::unique_ptr<Load>>& loads() const { return loads_; }

    // ---------------- Assembly / Step / 时间 ----------------
    Assembly& assembly() { return *assembly_; }
    const Assembly& assembly() const { return *assembly_; }
    Step& addStep(Step step);
    const std::vector<Step*>& steps() const { return steps_; }
    TimeControl& timeControl() { return timeControl_; }
    const TimeControl& timeControl() const { return timeControl_; }

    // ---------------- 装配接口 ----------------
    void buildTopology();
    void finalizeElements();
    void assembleLumpedMass();
    void summary(std::ostream& os) const;

private:
    std::string name_;

    std::vector<std::unique_ptr<Node>> nodeStore_;
    // Global pointer views retained for model-level traversal.
    std::vector<Node*> nodes_;

    std::vector<std::unique_ptr<Part>> partStore_;
    std::vector<Part*> parts_;

    std::vector<Element*> elementPtrs_;


    std::map<std::string, NodeSet> nodeSets_;
    std::map<std::string, ElementSet> elemSets_;

    std::map<std::string, std::unique_ptr<Material>> materials_;

    std::vector<std::unique_ptr<Section>> sections_;

    std::vector<std::unique_ptr<BoundaryCondition>> bcs_;
    std::vector<std::unique_ptr<Load>> loads_;
    std::unique_ptr<Assembly> assemblyStore_;
    Assembly* assembly_ = nullptr;
    std::vector<std::unique_ptr<Step>> stepStore_;
    std::vector<Step*> steps_;
    TimeControl timeControl_;

    OutputManager output_;

    std::vector<double> coordScratch_;
    std::vector<double> massScratch_;
};

} // namespace DGFEM




