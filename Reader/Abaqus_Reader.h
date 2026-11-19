#pragma once

#include "../Core/Reader_KeyFile.h"
#include "../Core/Step.h"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace DGFEM {

class FemModle;
class Part;
class Section;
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
    void handleSolidSection(const KeywordRecord& rec, FemModle& model);
    void handleShellSection(const KeywordRecord& rec, FemModle& model);
    void handleBeamSection(const KeywordRecord& rec, FemModle& model);
    void handleGasketSection(const KeywordRecord& rec, FemModle& model);
    void handleOrientation(const KeywordRecord& rec, FemModle& model);
    void handleBoundary(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleCload(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDload(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleAmplitude(const KeywordRecord& rec, FemModle& model);
    void handleAssembly(const KeywordRecord& rec, FemModle& model);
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
};

} // namespace DGFEM


