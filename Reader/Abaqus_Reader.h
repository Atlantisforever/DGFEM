#pragma once

#include "../Core/Reader_KeyFile.h"
#include "../Core/Step.h"

#include <map>
#include <memory>
#include <set>
#include <string>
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
//   *HEADING *PART *END PART *NODE *ELEMENT *NSET *ELSET *GENERATE
//   *MATERIAL *ELASTIC *DENSITY *PLASTIC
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
    struct Context {
        Part* currentPart = nullptr;
        std::string currentMaterial;
        int currentStepIndex = -1;      // 用索引而非指针，避免 vector 扩容导致悬空
        bool awaitingAnalysis = false;
        std::string currentElset;

        // Abaqus 的节点编号是“部件局部”的：每个 *PART（以及总装/内嵌实例块）
        // 都从 1 重新开始。下面两张表把当前作用域内的局部编号翻译成模型内
        // 唯一的全局编号，元素连接、*NSET、*NGEN、*ELGEN 全部走同一张表。
        std::map<int, int> nodeIdMap;        // 局部 -> 全局
        std::map<int, int> nodeIdReverseMap; // 全局 -> 局部
        // 每个 Part 的完整局部->全局映射（供 instance= 限定的 *NSET 使用）
        std::map<Part*, std::map<int, int>> partNodeIdMap;
        // 已应用实例定位（平移/转动）的部件，防止同一部件被多次变换
        std::set<Part*> placedParts;
        // 无 PART= 的内嵌几何实例：定位要等节点读完，在 *END INSTANCE 应用
        Instance* pendingEmbeddedInstance = nullptr;
    };

    void processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx);

    void handleHeading(const KeywordRecord& rec, FemModle& model);
    void handlePart(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNode(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNgen(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElement(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElgen(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNset(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElset(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleMaterial(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleHyperelastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handlePlastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDensity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEos(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleFilter(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleFixedMassScaling(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleBulkViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleInteraction(const KeywordRecord& rec, FemModle& model, Context& ctx);
    // 截面：Abaqus 允许 *SECTION 写在 *PART 内部（零件截面）或 *ASSEMBLY
    // 内部（装配截面）。两者都登记到模型级容器，零件内部的额外挂到所属 Part。
    void handleSolidSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleShellSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleBeamSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleGasketSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleSurfaceSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEulerianSection(const KeywordRecord& rec, FemModle& model, Context& ctx);
    // 统一的截面登记：模型拥有对象，当前 *PART 持有非拥有指针。
    void registerSection(FemModle& model, Context& ctx, std::unique_ptr<Section> section);
    void handleOrientation(const KeywordRecord& rec, FemModle& model);
    void handleBoundary(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleCload(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDload(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleAmplitude(const KeywordRecord& rec, FemModle& model);
    void handleAssembly(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleEndAssembly(const KeywordRecord& rec, FemModle& model);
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

    Step& ensureStep(FemModle& model, Context& ctx);

    // ---- 节点编号命名空间（Abaqus 节点号按 *PART 局部编号）----
    // 取当前作用域内 localId 对应的全局编号；首次出现时分配新编号并登记。
    int globalNodeIdFor(FemModle& model, Context& ctx, int localId);
    // 仅查表（不分配）；未登记时原样返回，保持旧行为。
    int lookupGlobalNodeId(const Context& ctx, int localId) const;
    // 进入新的编号作用域（*PART / *ASSEMBLY / 内嵌 *INSTANCE）。
    void resetNodeIdScope(Context& ctx);
    // 把实例的平移/转动应用到部件节点（只应用一次）。
    void applyInstancePlacement(const Instance& instance, Part& part, Context& ctx);
};

} // namespace DGFEM


