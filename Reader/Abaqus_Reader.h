#pragma once
#include <unordered_set>

#include "../Core/Reader_KeyFile.h"
#include "../Core/Step.h"
#include "../EngineModle/FEMModel/Materials/MaterialFactory.h"

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace DGFEM {

class FemModle;
class Part;
class Section;
class Instance;
class KeywordRecord;


// Abaqus .inp 读取器（继承链：Reader -> Reader_KeyFile -> Abaqus_Reader）
//
// 泛化设计：关键字驱动的状态机 + 工厂分派，不针对单一模型写死：
//   *HEADING *PART *END PART *NODE *NODAL THICKNESS *ELEMENT *NSET *ELSET *GENERATE
//   *MATERIAL *ELASTIC *SUPERELASTIC *DENSITY *PLASTIC
//   *SOLID SECTION *SHELL SECTION *BEAM SECTION
//   *ASSEMBLY *INSTANCE *END INSTANCE *END ASSEMBLY
//   *BOUNDARY *CLOAD *DLOAD *AMPLITUDE *BULK VISCOSITY
//   *STEP *STATIC *DYNAMIC,EXPLICIT *END STEP *OUTPUT *NODE OUTPUT *ELEMENT OUTPUT
// 未知关键字记录告警并保留原始数据，不静默丢弃。
//
// 单元通过 createElementByType 工厂按类型字符串创建（继承+多态）；
// 材料、截面、幅值同样走工厂/多态，保证可扩展到多种类型。
class Abaqus_Reader : public Reader_KeyFile {
public:
    ~Abaqus_Reader() override;   // 定义于 .cpp（那里 Amplitude 为完整类型）
    bool read(const std::string& path, FemModle& model) override;

private:
    // 单个编号作用域的映射：该作用域内的 INP 局部节点号 -> 模型全局节点号。
    // 具体属于模型级、Assembly 直属几何，还是某个计算 Part，由持有此表的 Context 成员决定。
    using NodeIdMap = std::map<int, int>;
    struct Context {
        // 读入期状态，只在一次 read() 调用内有效；指针均为非拥有引用，
        // 对象由 FemModle / Assembly / Instance 持有，读完 Context 即销毁。
        // 分三组：当前作用域游标 / 节点编号命名空间 / 文件级事实。

        // ---- 当前 INP 作用域：决定节点、单元、集合、截面和 BC/载荷归谁 ----

        // 当前 *PART 块；无 PART= 的内嵌 *INSTANCE 也会临时指向实例 Part。
        // nullptr 表示不在 Part 内；*NODE/*ELEMENT 写入该 Part。
        Part* currentPart = nullptr;

        // 当前 *INSTANCE 块；非空时节点、单元、集合、截面优先归该实例。
        // *END INSTANCE 时与 currentPart 一起清空，退出实例作用域。
        Instance* currentInstance = nullptr;

        // 是否位于 *ASSEMBLY ... *END ASSEMBLY 之间。
        // 无 Part/Instance 时，几何数据按 Assembly 作用域处理（直属几何/截面声明）。
        bool inAssembly = false;

        // 当前 *INSTANCE 解析失败（缺 NAME、PART 找不到、重名、定位非法）时置 true。
        // processKeyword 跳过后续关键字直到 *END INSTANCE，
        // 防止无效实例的内嵌几何漏进 Assembly 作用域。
        bool discardInstance = false;
        std::unordered_set<std::string> orderTwo; // 采用二阶运动学的实体截面控制名
        bool coupled = false; // 预扫全文件，使步前材料表按显式热力输入处理
        bool inProp = false;  // 当前处于 SURFACE INTERACTION 的属性子块中
        bool gapSet = false;  // 同一组接触属性只能定义一次摩擦生热

        // 当前正在收集的 *MATERIAL 定义。材料子关键字没有 *END MATERIAL，
        // 因此持续收集到下一个 *MATERIAL 或文件结束，再交给 MaterialFactory 创建。
        std::optional<MaterialDefinition> currentMaterial;

        // 当前 *STEP 在 FemModle::steps() 中的下标，-1 表示模型级（不在 Step 内）。
        // 决定 *BOUNDARY/*CLOAD/*DLOAD 和 Step 级集合归哪个分析步。
        int currentStepIndex = -1;

        // 当前 Step 中最近一个 *OUTPUT 请求的索引；
        // 后续 *NODE OUTPUT/*ELEMENT OUTPUT 等关键字附加到该请求。
        int currentOutputRequestIndex = -1;

        // *STEP 之后置 true，表示下一条分析关键字（*STATIC/*DYNAMIC/*FREQUENCY 等）
        // 用于确定当前步类型；识别或跳过后清空，避免普通关键字被误当成分析类型。
        bool awaitingAnalysis = false;

        // ---- 节点编号命名空间：INP 局部号 -> 模型全局号 ----
        // 各作用域都可从 1 开始编号，故分开缓存，避免同号互相覆盖。

        // 模型级节点（不属于任何 Part，含无 *PART 的平面 INP）的局部号 -> 全局号。
        NodeIdMap modelNodeIds;

        // Assembly 直属几何的局部号 -> 全局号；离开实例后仍保留，
        // 供后续 Assembly 级节点/集合继续引用同一命名空间。
        NodeIdMap assemblyNodeIds;

        // 全局号 -> 原始 INP 号 + 所属实例/网格作用域，反查用。
        // 只登记非定义作用域；源定义 Part 的节点始终使用局部号，不进入此表。
        std::unordered_map<int, Set::Member> nodeReferences;

        // 计算网格的局部号 -> 全局号（实例 / 普通 Part / 模型级 / Assembly 直属）。
        // Part* 唯一标识一套网格，同时隐含 (instance, part) 两维；
        // 源定义 Part 不在此表中，其节点由 Part::addDefinitionNode() 直接保存局部号。
        std::map<Part*, NodeIdMap> partNodeIdMap;

        // ---- 文件级事实 ----

        // 整个文件是否含 *ASSEMBLY，由 validateGeometryBlocks() 预扫描确定。
        // 有 Assembly 时 *PART 只是源定义网格（definition=true），实例才生成计算网格。
        bool hasAssembly = false;
    };

    bool readHeat(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx);

    void handleHeading(const KeywordRecord& rec, FemModle& model);
    void handlePart(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNode(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNgen(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNodalThickness(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElement(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElgen(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNset(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElset(const KeywordRecord& rec, FemModle& model, Context& ctx);
    NodeSet& createNodeSet(FemModle& model, const Context& ctx, const std::string& name);
    ElementSet& createElementSet(FemModle& model, const Context& ctx, const std::string& name);
    void readSetMembers(const KeywordRecord& rec, FemModle& model, Context& ctx, Set& set,
                        bool isNodeSet);
    void addSetId(const Context& ctx, Set& set, int id, const Instance* instance);
    void addSetReference(FemModle& model, Context& ctx, Set& set, bool isNodeSet,
                         const std::string& token, const Instance* defaultInstance);
    const Set* findSetReference(FemModle& model, const Context& ctx, const std::string& name,
                                bool isNodeSet, const Instance* instance) const;
    Part& elementPart(FemModle& model, const Context& ctx);
    void finalizeCurrentMaterial(FemModle& model, Context& ctx);
    void handleMaterial(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleHyperelastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleSuperelastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handlePlastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDensity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEos(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleFilter(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleFixedMassScaling(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleBulkViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleAdapt(const KeywordRecord& rec, FemModle& model, const Context& ctx);
    void handleInteraction(const KeywordRecord& rec, FemModle& model, Context& ctx);
    // 局部截面由 Part 持有，外部截面作为 Assembly 的布置声明登记。
    void handleSolidSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleShellSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleBeamSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleGasketSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleSurfaceSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEulerianSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void registerSection(FemModle& model, Context& ctx, std::unique_ptr<Section> section);
    void handleOrientation(const KeywordRecord& rec, FemModle& model);
    void handleBoundary(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleCload(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDload(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleAmplitude(const KeywordRecord& rec, FemModle& model);
    void handleAssembly(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEndAssembly(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleInstance(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEndInstance(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleStep(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleStatic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDynamic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleGenericAnalysis(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNodeOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElementOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEnergyOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);

    // BC/载荷归属：*STEP 块内出现时挂到当前 Step（Abaqus 组织逻辑），
    // *STEP 之前出现时保留在模型级（初始条件/模型级边界）。
    void storeBC(FemModle& model, Context& ctx, std::unique_ptr<BoundaryCondition> bc);
    void storeLoad(FemModle& model, Context& ctx, std::unique_ptr<Load> load);

    Step& getOrCreateCurrentStep(FemModle& model, Context& ctx);



    // ---- 节点编号命名空间（Abaqus 节点号按 *PART 局部编号）----
    // 取当前作用域内 localId 对应的全局编号；首次出现时分配新编号并登记。
    NodeIdMap& nodeIdMap(Context& ctx, const Instance* instance = nullptr);
    int globalNodeIdFor(FemModle& model, Context& ctx, int localId,
                        const Instance* instance = nullptr);
    void createInputNode(FemModle& model, Context& ctx, int id, double x, double y, double z);
    Instance& copyInstanceMesh(FemModle& model, Context& ctx, const Part& source, const std::string& name);
};

} // namespace DGFEM


