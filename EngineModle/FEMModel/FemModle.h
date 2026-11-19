#pragma once

#include "../../Core/Node.h"
#include "../../Core/Element.h"
#include "tool/set/Sets.h"
#include "tool/Amplitude/Amplitude.h"
#include "../../Core/Section.h"
#include "../../Core/AbaqusDataBlock.h"
#include "../../Core/OutputFilter.h"
#include "../../Core/MassScaling.h"
#include "Interaction/InteractionObject.h"
#include "../../Core/MassScaling.h"
#include "../../Core/Part.h"
#include "../../Core/Assembly.h"
#include "../../Core/Step.h"
#include "../../Core/TimeControl.h"
#include "../../Core/Orientation.h"
#include "../../Core/Material.h"
#include "Boundary/BoundaryCondition.h"
#include "Boundary/Load.h"
#include "../../Output/OutputManager.h"

#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <unordered_map>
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
    // 分配一个模型内唯一的节点编号（不创建节点）。Abaqus 的节点编号是
    // “部件局部”的，读取时用它把各部件重新编号到同一命名空间。
    int allocateNodeId();
    Node* findNode(int id);
    const Node* findNode(int id) const;
    const std::vector<Node*>& nodes() const { return nodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }

    // ---------------- Amplitude（*AMPLITUDE 幅值曲线注册表）----------------
    Amplitude* addAmplitude(std::unique_ptr<Amplitude> amp);   // 注册并建立名字索引
    Amplitude* findAmplitude(const std::string& name);         // 未找到返回 nullptr
    int numAmplitudes() const { return static_cast<int>(amplitudeStore_.size()); }

    // 局部ID <-> 整体ID 映射（组装专用）：局部ID 为压缩连续编号（= 节点在 nodes_ 中的序号）
    int globalIdOf(int localId) const;   // 局部ID -> 整体ID；无效返回 -1
    int localIdOf(int globalId) const;   // 整体ID -> 局部ID；未找到返回 -1
    const std::vector<int>& localToGlobalIds() const { return localToGlobalId_; }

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
    void addDataBlock(std::unique_ptr<AbaqusDataBlock> block);
    const std::vector<std::unique_ptr<AbaqusDataBlock>>& dataBlocks() const { return dataBlocks_; }
    void addOutputFilter(std::unique_ptr<OutputFilter> filter);
    const std::vector<std::unique_ptr<OutputFilter>>& outputFilters() const { return outputFilters_; }
    void addMassScaling(std::unique_ptr<MassScaling> scaling);
    const std::vector<std::unique_ptr<MassScaling>>& massScalings() const { return massScalings_; }
    void addInteraction(std::unique_ptr<InteractionObject> interaction);
    const std::vector<std::unique_ptr<InteractionObject>>& interactions() const { return interactions_; }

    // ---------------- Orientation model data ----------------
    Orientation& addOrientation(std::unique_ptr<Orientation> orientation);
    Orientation* findOrientation(const std::string& name);
    const std::vector<std::unique_ptr<Orientation>>& orientations() const { return orientations_; }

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
    void summary(std::ostream& os) const;

private:
    std::string name_;

    std::vector<std::unique_ptr<Node>> nodeStore_;
    // Global pointer views retained for model-level traversal.
    std::vector<Node*> nodes_;
    // 下一个可用的唯一节点编号（读取器按部件重编号时使用）
    int nextNodeId_ = 1;

    // 局部ID <-> 整体ID 映射（组装专用）：
    // 局部ID = 压缩连续编号（即节点在 nodes_ 中的序号），整体ID = inp 中的节点编号
    std::vector<int> localToGlobalId_;              // 局部ID(下标) -> 整体ID
    std::unordered_map<int, int> globalToLocalId_;  // 整体ID -> 局部ID（O(1) 查找）

    std::vector<std::unique_ptr<Part>> partStore_;
    std::vector<Part*> parts_;

    std::vector<Element*> elementPtrs_;


    std::map<std::string, NodeSet> nodeSets_;
    std::map<std::string, ElementSet> elemSets_;

    std::map<std::string, std::unique_ptr<Material>> materials_;

    std::vector<std::unique_ptr<Section>> sections_;
    std::vector<std::unique_ptr<AbaqusDataBlock>> dataBlocks_;
    std::vector<std::unique_ptr<OutputFilter>> outputFilters_;
    std::vector<std::unique_ptr<MassScaling>> massScalings_;
    std::vector<std::unique_ptr<InteractionObject>> interactions_;
    std::vector<std::unique_ptr<Orientation>> orientations_;
    std::unordered_map<std::string, Orientation*> orientationByName_;

    // *AMPLITUDE 幅值曲线注册表（所有权在此，BC/Load 经名字引用）
    std::vector<std::unique_ptr<Amplitude>> amplitudeStore_;
    std::unordered_map<std::string, Amplitude*> amplitudeByName_;

    std::vector<std::unique_ptr<BoundaryCondition>> bcs_;
    std::vector<std::unique_ptr<Load>> loads_;
    std::unique_ptr<Assembly> assemblyStore_;
    Assembly* assembly_ = nullptr;
    std::vector<std::unique_ptr<Step>> stepStore_;
    std::vector<Step*> steps_;
    TimeControl timeControl_;

    OutputManager output_;
};

} // namespace DGFEM






