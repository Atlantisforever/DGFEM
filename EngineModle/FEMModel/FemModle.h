#pragma once

#include "../../Core/Node.h"
#include "../../Core/Element.h"
#include "../../Core/DofManager.h"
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
#include <filesystem>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace DGFEM {

// Abaqus 风格有限元模型容器（数据与流程合一）。
//
// 装配所有权：FemModle -> Assembly -> Instance -> Part -> {Node, Element, Section}
//   - Element（含积分点 MaterialPointState）由 Part 拥有；
//   - 实例网格与源定义网格的 Node 由各自 Part 拥有；
//   - 模型/Assembly 直属 Node 由 FemModle::nodeStore_ 拥有；
//   - Material 全模型唯一，由 materials_ 按名称拥有；Section 只存非拥有指针。
// 模型拥有材料，Part 持有计算截面；Section 通过所属作用域的 ELSET 关联单元。
// 所有权用 unique_ptr 持有；指针向量为遍历视图；各对象间回程指针表达双向关系。
// 全模型视图：parts_ / nodes_ / elementPtrs_ 汇总直属几何与实例网格，仅供遍历。
class FemModle {
public:
    FemModle();
    explicit FemModle(std::string name);

    FemModle(const FemModle&) = delete;
    FemModle& operator=(const FemModle&) = delete;
    ~FemModle();

    const std::string& name() const { return name_; }
    void setName(std::string n) { name_ = std::move(n); }

    // ---------------- 流程 ----------------
    bool loadFromInp(const std::string& path);
    // 最近一次成功读入的关键字文件绝对路径，程序生成的模型可为空。
    const std::filesystem::path& inputFilePath() const noexcept { return inputFilePath_; }
    void buildDemoPlate(int nx, int ny, double lx, double ly);
    void run();
    // 拓扑绑定后显式调用。布局不完整时报告错误并保留未编号状态。
    const DofManager& buildDofManager();
    const DofManager& dofManager() const noexcept { return dofManager_; }

    OutputManager& output() { return output_; }
    const OutputManager& output() const { return output_; }

    // ---------------- 节点 ----------------
    Node* addNode(int id, double x, double y, double z = 0.0,
                  std::optional<int> externalId = std::nullopt, Part* part = nullptr);
    // 分配一个模型内唯一的节点编号（不创建节点）。Abaqus 的节点编号是
    // “部件局部”的，读取时用它把各部件重新编号到同一命名空间。
    int allocateNodeId();
    void recordInputNodeReference(int modelId, int inputId, const std::string& scope);
    Node* findNode(int id);
    const Node* findNode(int id) const;
    const std::vector<Node*>& nodes() const { return nodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }

    // ---------------- Amplitude（*AMPLITUDE 幅值曲线注册表）----------------
    Amplitude* addAmplitude(std::unique_ptr<Amplitude> amp);   // 注册并建立名字索引
    Amplitude* findAmplitude(const std::string& name);         // 未找到返回 nullptr
    int numAmplitudes() const { return static_cast<int>(amplitudeStore_.size()); }

    // 模型节点索引 <-> 模型内唯一节点编号；与原始 INP 编号和自由度编号独立。
    int globalIdOf(int localId) const;   // 局部ID -> 整体ID；无效返回 -1
    int localIdOf(int globalId) const;   // 整体ID -> 局部ID；未找到返回 -1
    std::vector<int> localToGlobalIds() const;  // 按 nodes() 顺序生成编号快照

    // ---------------- 单元 ----------------
    void registerElement(Element* elem);
    Element* findElement(int id);
    const Element* findElement(int id) const;
    const std::vector<Element*>& elements() const { return elementPtrs_; }
    int numElements() const { return static_cast<int>(elementPtrs_.size()); }

    // ---------------- Part ----------------
    Part& createPart(const std::string& name, bool definition = false);
    Instance& createInstance(const std::string& name, const std::string& sourcePartName = {});
    Part& defaultPart();
    Part* modelGeometryPart() const { return modelGeometryPart_; }
    Part* findPart(const std::string& name);
    Part* findInstancePart(const std::string& instanceName, const std::string& sourcePartName) const;
    const Node* findInstanceNode(const std::string& instanceName, const std::string& sourcePartName,
                                 int inputId) const;
    const std::vector<Part*>& parts() const { return parts_; }
    int numParts() const { return static_cast<int>(parts_.size()); }

    // ---------------- 集合 ----------------
    NodeSet& createNodeSet(const std::string& name);
    ElementSet& createElementSet(const std::string& name);
    NodeSet* findNodeSet(const std::string& name);
    ElementSet* findElementSet(const std::string& name);
    const SetCollection& sets() const { return sets_; }
    const std::map<std::string, NodeSet>& nodeSets() const { return sets_.nodeSets(); }
    const std::map<std::string, ElementSet>& elementSets() const { return sets_.elementSets(); }
    std::vector<const Node*> resolveNodeSet(const NodeSet& set) const;
    std::vector<const Node*> resolveNodeTarget(const std::string& target, const Step* step = nullptr) const;
    void validateElementSet(const ElementSet& set) const;
    bool elementSetContains(const ElementSet& set, const Element& element) const;

    // ---------------- 材料 / 截面 ----------------
    Material& addMaterial(std::unique_ptr<Material> mat);
    Material* findMaterial(const std::string& name);
    Section& addSection(std::unique_ptr<Section> sec);
    const std::map<std::string, std::unique_ptr<Material>>& materials() const { return materials_; }
    std::vector<const Section*> sections() const;  // 全模型计算截面的非拥有视图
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
    /**
     * 完成单元装配，使模型具备进入分析前所需的拓扑、截面和积分点状态。
     *
     * 主要工作：
     * 1. 应用实例的几何放置，并建立单元与节点之间的拓扑关系；
     * 2. 按作用域和优先级将截面绑定到单元，同时解析截面引用的材料；
     * 3. 为单元初始化积分点/材料点，并检查相关集合及节点厚度数据。
     *
     * 可在模型修改后再次调用；调用时会先清理单元已有的积分点和截面绑定。
     * 若集合或截面所需的数据校验失败，可能抛出 std::runtime_error。
     */
    void finalizeElements();
    void summary(std::ostream& os) const;

private:
    friend class Abaqus_Reader;
    friend class Part;
    void replaceElement(Element& previous, Element& replacement);
    const Part* setMemberPart(const Set& set, const Set::Member& member) const;
    const Node* modelNodeByInputId(int inputId) const;

    // ---- 模型标识与输入文件 ----
    std::string name_;
    std::filesystem::path inputFilePath_;

    // ---- 材料与方向 ----
    // 类间联络。材料的生命周期覆盖引用它的截面和积分点。
    std::map<std::string, std::unique_ptr<Material>> materials_; // 模型按名称持有材料，供截面和材料点绑定
    std::vector<std::unique_ptr<Orientation>> orientations_;
    std::unordered_map<std::string, Orientation*> orientationByName_; // 方向名称到模型持有的 Orientation

    // ---- Part 与直属几何 ----
    std::vector<std::unique_ptr<Node>> nodeStore_; // 模型与 Assembly 直属节点
    std::vector<std::unique_ptr<Part>> partStore_; // 直属 Part 与读入期间的源 Part
    Part* modelGeometryPart_ = nullptr;           // 模型级几何的非拥有入口

    // ---- Assembly ----
    // 类间联络。模型持有 Assembly，再由 Assembly 持有 Instance，Instance 持有计算 Part。
    std::unique_ptr<Assembly> assembly_ = std::make_unique<Assembly>();

    // ---- 全模型拓扑视图与节点索引 ----
    // 类间联络。以下指针视图汇总直属几何和实例网格，供拓扑绑定、自由度准备和输出遍历。
    std::vector<Part*> parts_;          // 计算 Part 视图，按 Part 遍历单元及节点
    std::vector<Node*> nodes_;          // 按模型容器下标访问节点
    std::vector<Element*> elementPtrs_; // 全模型单元视图，由 Part 登记及更新
    std::unordered_map<int, int> globalToLocalId_;             // 模型节点号到 nodes_ 下标，供单元绑定
    std::unordered_map<int, const Node*> modelNodesByInputId_; // 原始 INP 标签到模型级节点，供外部目标解析
    int nextNodeId_ = 1;
    std::unordered_map<int, std::string> missingInputNodeLabels_;

    // ---- 模型级集合、边界、载荷与关键字数据 ----
    SetCollection sets_; // 模型级集合，由边界和载荷目标解析使用
    std::vector<std::unique_ptr<Amplitude>> amplitudeStore_;
    std::unordered_map<std::string, Amplitude*> amplitudeByName_; // 幅值名到模型持有的 Amplitude，供边界和载荷查询
    std::vector<std::unique_ptr<BoundaryCondition>> bcs_;
    std::vector<std::unique_ptr<Load>> loads_;
    std::vector<std::unique_ptr<AbaqusDataBlock>> dataBlocks_;
    std::vector<std::unique_ptr<OutputFilter>> outputFilters_;
    std::vector<std::unique_ptr<MassScaling>> massScalings_;
    std::vector<std::unique_ptr<InteractionObject>> interactions_;

    // ---- Step 与分析时间 ----
    std::vector<std::unique_ptr<Step>> stepStore_; // 模型持有分析步，每个 Step 回指同一 Assembly
    std::vector<Step*> steps_;                    // 非拥有视图，按 INP 顺序访问分析步
    TimeControl timeControl_;

    // ---- 运行状态与输出 ----
    DofManager dofManager_;
    OutputManager output_;
};

} // namespace DGFEM






