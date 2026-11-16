#pragma once

#include "../Core/Reader_KeyFile.h"
#include "../Core/Step.h"

#include <string>

namespace DGFEM {

class FemModle;
class ElasticMaterial;
class Part;

// Abaqus .inp 读取器
// 阶段二支持关键字：
//   *PART *NODE *ELEMENT *NSET *ELSET *MATERIAL *ELASTIC *DENSITY
//   *SOLID SECTION *BOUNDARY *CLOAD *DLOAD
//   *STEP *STATIC *DYNAMIC,EXPLICIT *END STEP
//   *OUTPUT *NODE OUTPUT *ELEMENT OUTPUT
// 未知关键字输出警告并保留原始内容
class Abaqus_Reader : public Reader_KeyFile {
public:
    bool read(const std::string& path, FemModle& model) override;

private:
    // 读取过程中的上下文（当前 Part、当前材料、当前分析步等）
    struct Context {
        Part* currentPart = nullptr;   // 当前 *PART 段落，后续 *ELEMENT 归入它
        std::string currentMaterial;
        Step* currentStep = nullptr;
        std::string currentElset;      // *ELEMENT 的 ELSET 选项
    };

    void processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx);

    void handleHeading(const KeywordRecord& rec, FemModle& model);

    void handlePart(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNode(const KeywordRecord& rec, FemModle& model);
    void handleElement(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNset(const KeywordRecord& rec, FemModle& model);
    void handleElset(const KeywordRecord& rec, FemModle& model);
    void handleMaterial(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElastic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDensity(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleSolidSection(const KeywordRecord& rec, FemModle& model);
    void handleBoundary(const KeywordRecord& rec, FemModle& model);
    void handleCload(const KeywordRecord& rec, FemModle& model);
    void handleDload(const KeywordRecord& rec, FemModle& model);
    void handleStep(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleStatic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleDynamic(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleNodeOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);
    void handleElementOutput(const KeywordRecord& rec, FemModle& model, Context& ctx);

    static Step& ensureStep(FemModle& model, Context& ctx);
};

} // namespace DGFEM
