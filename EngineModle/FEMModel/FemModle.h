#pragma once

#include "../../Core/Node.h"
#include "../../Core/Element.h"
#include "../../Core/DofManager.h"
#include "AdaptiveMesh/AdaptiveMesh.h"
#include "tool/set/Sets.h"
#include "tool/Amplitude/Amplitude.h"
#include "../../Core/Section.h"
#include "../../Core/AbaqusDataBlock.h"
#include "../../Core/OutputFilter.h"
#include "../../Core/MassScaleManager.h"
#include "Interaction/InteractionObject.h"
#include "Interaction/Binding/RigidBody.h"
#include "Interaction/Contact/ContactManager.h"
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
class Reader;

class AdaptiveMesh;

// 已提交的模型能量，外功及阻尼功在当前分析步内累计。
struct ModelEnergy {
    double kinetic;
    std::optional<double> internal;
    double externalWork;
    double dampingWork;
    std::optional<double> balanceError;
};

// Abaqus 风格有限元模型容器（数据与流程合一）。
//
// 装配所有权：FemModle -> Assembly -> Instance -> Part -> {Node, Element, Section}
//   - Element（含积分点 MaterialPointState）由 Part 拥有；
//   - 实例网格与源定义网格的 Node 由各自 Part 拥有；
//   - 模型/Assembly 直属 Node 由 FemModle::nodeStore_ 拥有；
//   - 材料由 materials_ 按名称持有，Part 持有计算截面并通过对应作用域的 ELSET 关联单元。
// 直属 Part 由模型持有。Part::model() 回查模型，实例 Part 另有 Part::instance() 回查实例。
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
    bool loadModel(const std::string& path, Reader& reader);
    // 最近一次成功读入的关键字文件绝对路径，程序生成的模型可为空。
    const std::filesystem::path& inputFilePath() const noexcept { return inputFilePath_; }
    void buildDemoPlate(int nx, int ny, double lx, double ly);
    void run();
    // 为选定实例初始化共边邻接，调用前须完成装配拓扑绑定。
    const AdaptiveMesh& initAdapt(Part& part);
    const std::vector<AdaptConfig>& adaptCfg() const noexcept { return adaptCfg_; }
    void constrainAccel();
    const Element* adaptStep(const Step& step);
    void writeAdapt(std::ostream& out) const;
    // 将自适应配置块写入指定文件，供模型级 INP 输入复用。
    void writeAdapt(const std::filesystem::path& path) const;
    // 拓扑绑定后显式调用。布局不完整时报告错误并保留未编号状态。
    const DofManager& buildDofManager();
    // 自适应提交后刷新活动布局，保留历史全局自由度编号。
    const DofManager& buildAdaptiveDofs();
    void assembleMass(bool initRigid = true);
    MassScaleManager& scaling() { return scale_; }
    const MassScaleManager& scaling() const { return scale_; }
    // 本轮所有变更单元均须传入，包括休眠单元。调用前刷新自由度布局。
    // 无法限定影响范围时使用 assembleMass()。
    void updateMass(const std::vector<const Element*>& changed);
    // 基于已提交状态，应用当前分析步的初始边界条件。
    void initModelState(const Step& step);
    const ContactManager& contact() const { return contact_; }
    void syncContactMass(const std::vector<double>& mass) { contact_.syncMass(*this,mass); }
    void acceptContact() { contact_.accept(); }
    // 装配节点力并返回给出最小稳定增量的单元。各单元在求内力时更新积分点状态。
    const Element& getForce(const Step& step, TimeControl* clock);
    const Element* assembleForces(const Step& step, TimeControl* clock);
    const std::vector<std::unique_ptr<RigidBody>>& bodies() const { return bodies_; }
    void getExtForce(const Step& step, TimeControl* clock);
    void calcAccel();
    // 由首个半步的给定运动反算受约束自由度的步初加速度。
    void initAccelBC(const TimeControl* clock);
    // Box 6.1 第 5 步。按时钟增量更新所有计算节点的半步速度。
    void updataHalfVel(const TimeControl* clock);
    // Box 6.1 第 6 步。把本步约束施加到节点的半步速度。
    void applyHalfVBC(const TimeControl* clock, const Step& step);
    // Box 6.1 第 7 步。用施加约束后的半步速度推进位移。
    void updataDisp(const TimeControl* clock);
    // 在写入步末速度前，由相邻整点速度更新受约束自由度的加速度。
    void applyAccelBC(const TimeControl* clock);
    void updataVel(const TimeControl* clock);
    double kineticEnergy() const { return calcKinetic(nullptr); }
    ModelEnergy checkEnergy();
    void calcTrialAccel(std::vector<double>& accel) const;
    // 下标从 0 开始，与求解器的全局自由度向量一致。
    const BoundaryCondition* nodeBC(std::size_t index) const noexcept;
    // 按当前网格预览指定步的机械约束，不修改节点状态或推进时间。
    std::vector<const BoundaryCondition*> nodeBCs(const Step& step) const;
    double bcValue(const BoundaryCondition& bc, double time, const TimeControl& clock);
    const std::optional<ModelEnergy>& energy() const noexcept { return stepEnergy_.current; }
    ModelEnergy calcEnergy(const std::vector<double>& vel, double extWork,
                           double dampWork, bool bcWork) const;
    void setEnergy(const ModelEnergy& energy, bool bcWork) noexcept;
    const DofManager& dofManager() const noexcept { return dofManager_; }
    // 在增量之间修改计算网格，修改完成后须重建自由度并重新装配质量。
    void setMeshActive(Node& node, bool active);
    void setMeshActive(Element& elem, bool active);

    OutputManager& output() { return output_; }
    const OutputManager& output() const { return output_; }

    // ---------------- 节点 ----------------
    Node* addNode(int id, double x, double y, double z = 0.0,
                  std::optional<int> externalId = std::nullopt, Part* part = nullptr);
    // 自适应新增节点先休眠，按指定的独立分量追加稳定全局自由度号。
    // coords 使用 Instance 定位前的 Part 参考坐标，由 addNode 统一施加定位。
    Node* addAdaptiveNode(Part& part, int localId, const std::array<double, 3>& coords,
                          const Node::DofMask& dofs);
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
    struct ElementLocation {
        const Part* part;
        std::size_t localIndex; // 计算 Part 的 elements() 中从 0 开始的下标
    };
    std::optional<ElementLocation> elementLocation(std::size_t globalId) const;
    // 按模型全局号定位活动或休眠单元。无效编号抛出 out_of_range。
    Element& elemById(std::size_t globalId);
    const Element& elemById(std::size_t globalId) const;
    struct PartAddr {
        const Instance* instance; // 所属计算实例，通过 instance->part() 访问计算 Part
        int localId;              // 实例 Part 中的标签，原始网格沿用 INP 编号
    };
    // 全局编号转实例地址。未知编号和无实例归属的对象返回 nullopt。
    std::optional<PartAddr> nodeAddr(int globalId) const;
    std::optional<PartAddr> elemAddr(std::size_t globalId) const;
    // 反向解析同一实例中的局部标签。实例必须属于本模型。
    std::optional<int> nodeId(const Instance& instance, int localId) const;
    std::optional<std::size_t> elemId(const Instance& instance, int localId) const;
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
    std::vector<const Element*> resolveElementTarget(const std::string& target, const Step* scope,
                                                     const Instance* instance = nullptr) const;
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
    TimeControl& timeControl() { return *timeControl_; }
    const TimeControl& timeControl() const { return *timeControl_; }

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
    bool hasHeatStep() const;
    double absZero() const { return absZero_; }
    void advanceHeat(const Step& step, const std::vector<double>& start,
                     const std::vector<double>& input, const std::vector<double>& work,
                     double& residual, bool accept);
    // 单次静态装配使用当前构形。显式推进时由求解器传入本步的体热源历史。
    double assembleHeat(const Step* step = nullptr,
                        std::array<std::vector<double>,2>* bfHist = nullptr);
    void prepareInput(); // 仅装配初始自由度和温度，不推进时间
    const std::vector<HeatSlot>& heatSlots() const { return heatSlots_; }
    void summary(std::ostream& os) const;

private:
    void checkMass() const;
    void bindRigid();
    std::vector<std::unique_ptr<RigidBody>> bodies_; // 全模型刚体，跨分析步复用
    void addMass(const Element& elem, std::vector<Node::Mass>& mass,
                 const std::unordered_map<int, std::size_t>* slots = nullptr) const;
    friend class Abaqus_Reader;
    std::vector<std::pair<std::string,double>> initTemp_; // 初温目标及其给定值
    double absZero_ = 0.; // 当前单位制的绝对零度
    std::vector<HeatSlot> heatSlots_;
    friend class AdaptiveMesh;
    friend class Part;
    void registerElement(Element& elem, const Part& part, std::size_t localIndex);
    Element* lookupElem(std::size_t globalId) const;
    void replaceElement(Element& previous, Element& replacement);
    void checkAdapt();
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
    std::vector<ElementLocation> elementLocations_; // 下标为全局单元号减 1
    std::unordered_map<int, int> globalToLocalId_;             // 模型节点号到 nodes_ 下标，供单元绑定
    std::unordered_map<int, const Node*> modelNodesByInputId_; // 原始 INP 标签到模型级节点，供外部目标解析
    int lastNode_ = 0; // 已分配或登记的最大模型节点号
    std::unordered_map<int, std::string> missingInputNodeLabels_;

    // ---- 模型级集合、边界、载荷与关键字数据 ----
    SetCollection sets_; // 模型级集合，由边界和载荷目标解析使用
    std::vector<std::unique_ptr<Amplitude>> amplitudeStore_;
    std::unordered_map<std::string, Amplitude*> amplitudeByName_; // 幅值名到模型持有的 Amplitude，供边界和载荷查询
    std::vector<std::unique_ptr<BoundaryCondition>> bcs_;
    std::vector<const BoundaryCondition*> stepBCs_;
    const Step* bcStep_ = nullptr; // 当前约束表对应的分析步
    std::vector<std::unique_ptr<Load>> loads_;
    struct LoadFace {
        const Element* elem;
        std::string face;
    };
    // 每步绑定一次，保留定义步以确定局部集合和步时间幅值的作用域。
    struct BoundFilm {
        const FilmBC* data;
        const Step* scope;
        const Amplitude* sinkAmp;
        const Amplitude* filmAmp;
        std::vector<LoadFace> faces;
    };
    std::vector<BoundFilm> films_;
    void bindFilms(const Step& step);
    void applyFilms(const Step& step, std::vector<HeatSlot>& slots,
                    const std::vector<std::size_t>& index, std::vector<double>& maxFilm) const;
    struct BoundLoad {
        double magnitude = 0.0;
        const Amplitude* amp = nullptr;
        std::optional<double> endTime; // 已继承的步时间幅值在声明步末保持
        int comp = 0;
        std::vector<Node*> nodes;
        const DistributedLoad* dist = nullptr;
        std::vector<LoadFace> faces;
    };
    const Step* loadStep_ = nullptr;
    std::vector<BoundLoad> boundLoads_;
    void bindExtLoads(const Step& step);
    ContactManager contact_; // 当前步各接触对的离散算法、黏滑历史和节点结果
    void bindContact(const Step& step);
    // AMR changes active topology without changing the Step. Rebuild all bound
    // boundary, contact and load views against the committed active mesh.
    void rebindMeshDependentInteractions(const Step& step);
    std::vector<LoadFace> loadFaces(const std::string& target, const Step* scope) const;
    std::vector<std::unique_ptr<AbaqusDataBlock>> dataBlocks_;
    std::vector<std::unique_ptr<OutputFilter>> outputFilters_;
    std::vector<std::unique_ptr<MassScaling>> massScalings_;
    MassScaleManager scale_; // 分析步之间保留机械质量倍率与附加动能
    std::vector<std::unique_ptr<InteractionObject>> interactions_;

    // ---- Step 与分析时间 ----
    std::unique_ptr<TimeControl> timeControl_ = std::make_unique<TimeControl>(); // Step 借用同一时钟
    std::vector<std::unique_ptr<Step>> stepStore_; // 模型持有分析步，每个 Step 回指同一 Assembly
    std::vector<Step*> steps_;                    // 非拥有视图，按 INP 顺序访问分析步

    struct StepEnergy {
        std::optional<ModelEnergy> current;  // 最近一次已验收的能量和累计功
        double startKinetic = 0.0;           // 步初动能，用于计算动能变化
        std::optional<double> startInternal; // 步初内能，用于计算内能变化
        bool hasBCWork = false;              // 本步已有给定运动，计算平衡时需计入反力功
    };
    StepEnergy stepEnergy_;
    // 位移推进前的自由度状态，用于比较本增量两端的运动与力。
    struct DofStart {
        double disp;
        double vel;
        double ext;
        double damp;
    };
    std::vector<DofStart> dofStart_;
    // 沿用上一分析步的 STEP TIME 幅值时，取定义步结束时的值。
    std::unordered_map<const BoundaryCondition*,double> heldTime_;
    // 参考点和显式热力节点按幅值增量施加位移，换步时保留实际构形。
    bool useDrive(const Node& node) const;
    std::optional<double> driveRate(const BoundaryCondition& bc, double start, double end,
                                    const TimeControl& clock);
    double halfBCVel(const BoundaryCondition& bc, double disp, double midTime,
                     double endTime, double dt, const TimeControl& clock);
    // 根据已施加的运动边界条件求该自由度的步末整点速度。
    double fullBCVel(const BoundaryCondition& bc, const Node& node, int comp,
                     const TimeControl& clock);
    void saveIncrState();
    double calcKinetic(const std::vector<double>* vel) const;

    // ---- 运行状态与输出 ----
    DofManager dofManager_;
    bool massReady_ = false; // 局部更新前须完成一次完整装配
    std::unique_ptr<AdaptiveMesh> adapt_; // 按需创建的网格自适应管理器
    std::vector<AdaptConfig> adaptCfg_; // 模型级自适应关键字配置，保留原作用域
    OutputManager output_;
};

} // namespace DGFEM






