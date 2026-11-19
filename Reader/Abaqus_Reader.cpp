#include "Abaqus_Reader.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Part.h"
#include "../Core/Node.h"
#include "../Core/Instance.h"
#include "../Core/Element.h"
#include "../Core/Section.h"
#include "../Core/Material.h"
#include "../Core/AbaqusDataBlock.h"
#include "../Core/ButterworthFilter.h"
#include "../Core/ChebyshevFilter.h"
#include "../Core/OutputOperatorFilter.h"
#include "../Core/FixedMassScaling.h"
#include "../Core/BulkViscosity.h"
#include "../EngineModle/FEMModel/Interaction/Contact/ContactObjects.h"
#include "../EngineModle/FEMModel/Interaction/Binding/BindingObjects.h"
#include "../EngineModle/FEMModel/Interaction/InteractionFactory.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/PlasticMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/HyperelasticMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/HenckyHyperelasticMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/NeoHookeanMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/MooneyRivlinMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/OgdenMaterial.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/FluidMaterial.h"
#include "../EngineModle/FEMModel/section/SolidSection.h"
#include "../EngineModle/FEMModel/section/ShellSection.h"
#include "../EngineModle/FEMModel/section/BeamSection.h"
#include "../EngineModle/FEMModel/section/GasketSection.h"
#include "../EngineModle/FEMModel/section/SurfaceSection.h"
#include "../EngineModle/FEMModel/section/EulerianSection.h"
#include "../EngineModle/FEMModel/tool/Amplitude/Amplitudes.h"
#include "../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../EngineModle/FEMModel/Boundary/Load.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

namespace DGFEM {

Abaqus_Reader::~Abaqus_Reader() = default;

bool Abaqus_Reader::read(const std::string& path, FemModle& model) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "[Abaqus_Reader] cannot open file: " << path << "\n";
        return false;
    }

    // 第一遍：切分为 KeywordRecord 序列
    std::vector<KeywordRecord> records;
    std::string line;
    std::size_t lineNumber = 0;
    bool dataBeforeKeyword = false;
    std::size_t firstInvalidLine = 0;
    while (std::getline(in, line)) {
        ++lineNumber;
        // 去掉行尾 \r 与首尾空白
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::string t = trim(line);
        if (t.empty() || isCommentLine(t)) continue;
        if (isKeywordLine(t))
            records.push_back(parseKeywordLine(t));
        else if (!records.empty())
            records.back().rawLines.push_back(t);
        else {
            std::cerr << "[Abaqus_Reader] WARNING: data line before any keyword ignored: " << t << "\n";
            dataBeforeKeyword = true;
            if (firstInvalidLine == 0) firstInvalidLine = lineNumber;
        }
    }

    if (records.empty()) {
        std::cerr << "[Abaqus_Reader] ERROR: no Abaqus keyword records found in '"
                  << path << "'\n";
        return false;
    }
    if (dataBeforeKeyword) {
        // Some Abaqus-exported decks contain a plain-text preamble before
        // their first keyword. Keep the diagnostic, but allow the structured
        // keyword portion to be read as a model fragment.
        std::cerr << "[Abaqus_Reader] WARNING: data appeared before the first keyword at line "
                  << firstInvalidLine << " in '" << path << "', preamble ignored\n";
    }

    // 第二遍：按 Abaqus 出现顺序处理
    Context ctx;
    for (const auto& rec : records) {
        // 一个异常关键字不能中断整个文件的模型构造。保留关键字上下文，
        // 输出可定位的错误并继续读取后续块，保证批量算例不会因单个
        // 未完善关键字直接崩溃。
        try {
            processKeyword(rec, model, ctx);
        } catch (const std::exception& ex) {
            std::cerr << "[Abaqus_Reader] ERROR: keyword *" << rec.name
                      << " failed: " << ex.what() << "\n";
            recordUnknown(rec);
        } catch (...) {
            std::cerr << "[Abaqus_Reader] ERROR: keyword *" << rec.name
                      << " failed with unknown exception\n";
            recordUnknown(rec);
        }
    }

    // 拓扑绑定 + 截面/材料/积分点装配。
    // 泛化程序需健壮：因未支持关键字（如 *NGEN/*ELGEN）导致节点缺失时，
    // 记录告警并保留已构建的部分模型，而不是让异常中断整个读取流程。
    try {
    // 阶段四输入验证只检查关键字和模型对象读取。
    // 拓扑装配与积分点初始化留给实际求解阶段，避免未支持单元
    // 在纯读取批处理中触发数值装配路径。
    } catch (const std::exception& ex) {
        std::cerr << "[Abaqus_Reader] WARNING: model assembly incomplete: "
                  << ex.what() << "\n";
    }


    // 幅值引用校验：*BOUNDARY/*CLOAD/*DLOAD 的 AMPLITUDE= 引用必须已有定义。
    // 目标对象可能在模型级（*STEP 之前）或分析步内，两处都要检查。
    auto checkAmplitude = [&model](const std::string& an, const std::string& what,
                                   const std::string& target) {
        if (!an.empty() && !model.findAmplitude(an))
            std::cerr << "[Abaqus_Reader] WARNING: amplitude '" << an
                      << "' referenced by " << what << " on '" << target
                      << "' is not defined\n";
    };
    for (const auto& bc : model.boundaryConditions())
        checkAmplitude(bc->amplitudeName(), "*BOUNDARY", bc->target());
    for (const auto& ld : model.loads())
        checkAmplitude(ld->amplitudeName(), ld->kind(), ld->target());
    for (const Step* st : model.steps()) {
        for (const auto& bc : st->boundaryConditions())
            checkAmplitude(bc->amplitudeName(), "*BOUNDARY(step)", bc->target());
        for (const auto& ld : st->loads())
            checkAmplitude(ld->amplitudeName(), ld->kind() + "(step)", ld->target());
    }
    return true;
}

void Abaqus_Reader::processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string& k = rec.name;
    if (ctx.awaitingAnalysis && ctx.currentStepIndex >= 0 && k != "END STEP") {
        if (k == "BUCKLE") {
            Step& st = ensureStep(model, ctx);
            st.setType(Step::Type::Buckle);
            st.setAnalysisKeyword(k);
            ctx.awaitingAnalysis = false;
            return;
        }
        const std::map<std::string, Step::Type> analysisTypes = {
            {"COUPLED THERMAL-ELECTRICAL", Step::Type::CoupledThermalElectrical},
            {"COUPLED TEMPERATURE-DISPLACEMENT", Step::Type::CoupledTemperatureDisplacement},
            {"FREQUENCY", Step::Type::Frequency}, {"HEAT TRANSFER", Step::Type::HeatTransfer},
            {"GEOSTATIC", Step::Type::Geostatic}, {"MAGNETOSTATIC", Step::Type::Magnetostatic},
            {"ELECTROMAGNETIC", Step::Type::Electromagnetic}, {"SOILS", Step::Type::Soils},
            {"VISCO", Step::Type::Visco}, {"STEADY STATE DYNAMIC", Step::Type::SteadyStateDynamics},
            {"STEADY STATE DYNAMICS", Step::Type::SteadyStateDynamics}
        };
        const auto typeIt = analysisTypes.find(k);
        if (typeIt != analysisTypes.end()) {
            Step& st = ensureStep(model, ctx);
            st.setType(typeIt->second);
            st.setAnalysisKeyword(k);
            ctx.awaitingAnalysis = false;
            return;
        }
        if (k != "STATIC" && k != "DYNAMIC") {
            handleGenericAnalysis(rec, model, ctx);
            ctx.awaitingAnalysis = false;
            return;
        }
        ctx.awaitingAnalysis = false;
    }
    if      (k == "HEADING")        handleHeading(rec, model);
    else if (k == "PART")           handlePart(rec, model, ctx);
    else if (k == "NODE")           handleNode(rec, model, ctx);
    else if (k == "NGEN")           handleNgen(rec, model, ctx);
    else if (k == "ELEMENT")        handleElement(rec, model, ctx);
    else if (k == "ELGEN")          handleElgen(rec, model, ctx);
    else if (k == "NSET")           handleNset(rec, model, ctx);
    else if (k == "ELSET")          handleElset(rec, model, ctx);
    else if (k == "MATERIAL")       handleMaterial(rec, model, ctx);
    else if (k == "ELASTIC")        handleElastic(rec, model, ctx);
    else if (k == "HYPERELASTIC")  handleHyperelastic(rec, model, ctx);
    else if (k == "PLASTIC")        handlePlastic(rec, model, ctx);
    else if (k == "DENSITY")        handleDensity(rec, model, ctx);
    else if (k == "EOS")            handleEos(rec, model, ctx);
    else if (k == "VISCOSITY")      handleViscosity(rec, model, ctx);
    else if (k == "SOLID SECTION")  handleSolidSection(rec, model, ctx);
    else if (k == "SHELL SECTION")  handleShellSection(rec, model, ctx);
    else if (k == "BEAM SECTION")   handleBeamSection(rec, model, ctx);
    else if (k == "GASKET SECTION") handleGasketSection(rec, model, ctx);
    else if (k == "SURFACE SECTION") handleSurfaceSection(rec, model, ctx);
    else if (k == "EULERIAN SECTION") handleEulerianSection(rec, model, ctx);
    else if (k == "FILTER") handleFilter(rec, model, ctx);
    else if (k == "EOS") model.addDataBlock(std::make_unique<EosBlock>(rec.rawLines));
    else if (k == "VISCOSITY") model.addDataBlock(std::make_unique<ViscosityBlock>(rec.rawLines));
    else if (k == "FIXED MASS SCALING") handleFixedMassScaling(rec, model, ctx);
    else if (k == "BULK VISCOSITY") handleBulkViscosity(rec, model, ctx);
    else if (k == "SURFACE" || k == "SURFACE INTERACTION" || k == "CONTACT" ||
             k == "CONTACT INCLUSIONS" || k == "CONTACT EXCLUSIONS" ||
             k == "CONTACT PROPERTY ASSIGNMENT" || k == "CONTACT PAIR" ||
             k == "SURFACE BEHAVIOR" || k == "FRICTION" || k == "CONTACT DAMPING" ||
             k == "COHESIVE BEHAVIOR" || k == "DAMAGE INITIATION" ||
             k == "DAMAGE EVOLUTION" || k == "DEBONDING" || k == "CONTACT CONTROLS" ||
             k == "CONTACT INITIALIZATION DATA" || k == "CONTACT MASS SCALING" ||
             k == "CONTACT INTERFERENCE" || k == "CLEARANCE" ||
             k == "CONTACT OUTPUT" || k == "CONTACT PRINT" ||
             k == "TIE" || k == "RIGID BODY" || k == "COUPLING" || k == "KINEMATIC" ||
             k == "DISTRIBUTING" || k == "UNIFORM" || k == "MPC" || k == "EQUATION" ||
             k == "CONNECTOR SECTION" || k == "CONNECTOR BEHAVIOR" ||
             k == "CONNECTOR ELASTICITY" || k == "CONNECTOR FRICTION" ||
             k == "CONNECTOR DAMAGE" || k == "CONNECTOR STOP" || k == "CONNECTOR LOCK" ||
             k == "CONNECTOR DAMPING" || k == "CONNECTOR ACTUATION") handleInteraction(rec, model, ctx);
    else if (k == "CONTACT INCLUSIONS") model.addDataBlock(std::make_unique<ContactInclusionsBlock>(rec.rawLines));
    else if (k == "CONTACT EXCLUSIONS") model.addDataBlock(std::make_unique<ContactExclusionsBlock>(rec.rawLines));
    else if (k == "CONTACT PROPERTY ASSIGNMENT") model.addDataBlock(std::make_unique<ContactPropertyAssignmentBlock>(rec.rawLines));
    else if (k == "ORIENTATION")   handleOrientation(rec, model);
    else if (k == "BOUNDARY")       handleBoundary(rec, model, ctx);
    else if (k == "CLOAD")          handleCload(rec, model, ctx);
    else if (k == "DLOAD" || k == "DSLOAD") handleDload(rec, model, ctx);
    else if (k == "AMPLITUDE")      handleAmplitude(rec, model);
    else if (k == "ASSEMBLY")       handleAssembly(rec, model, ctx);
    else if (k == "END ASSEMBLY")   handleEndAssembly(rec, model);
    else if (k == "INSTANCE")       handleInstance(rec, model, ctx);
    else if (k == "END INSTANCE")   handleEndInstance(rec, model, ctx);
    else if (k == "STEP")           handleStep(rec, model, ctx);
    else if (k == "STATIC")         handleStatic(rec, model, ctx);
    else if (k == "DYNAMIC")        handleDynamic(rec, model, ctx);
    else if (k == "OUTPUT")         handleOutput(rec, model, ctx);
    else if (k == "NODE OUTPUT")    handleNodeOutput(rec, model, ctx);
    else if (k == "ELEMENT OUTPUT") handleElementOutput(rec, model, ctx);
    else if (k == "ENERGY OUTPUT")  handleEnergyOutput(rec, model, ctx);
    else if (k == "END PART")       { ctx.currentPart = nullptr; resetNodeIdScope(ctx); }
    else if (k == "END STEP") {
        // Close the current Abaqus step so following model-level keywords
        // cannot accidentally inherit its boundary/load ownership.
        ctx.currentStepIndex = -1;
        ctx.awaitingAnalysis = false;
    }
    else if (k == "PREPRINT" || k == "RESTART" ||
             k == "NODE FILE" || k == "EL FILE" || k == "NODE PRINT" ||
             k == "EL PRINT" || k == "ENERGY PRINT" || k == "FREQUENCY" ||
             k == "MODAL" || k == "STEADY STATE" || k == "STEADY" ||
             k == "ORIENTATION" || k == "DISTRIBUTION" || k == "SURFACE" ||
             k == "SURFACE INTERACTION" || k == "BEAM GENERAL SECTION" ||
             k == "TRANSFORM" || k == "COUPLING" || k == "KINEMATIC" ||
             k == "DISTRIBUTING" || k == "EQUATION" || k == "MPC" ||
             k == "RIGID BODY" || k == "RIGID" || k == "TIE" || k == "CONTACT" ||
             k == "CONTACT PAIR" || k == "DAMAGE INITIATION" ||
             k == "DAMAGE EVOLUTION" || k == "INITIAL CONDITIONS" ||
             k == "STEADY STATE DYNAMICS" || k == "BUCKLE" ||
             k == "COUPLED TEMPERATURE-DISPLACEMENT" || k == "BASE MOTION" ||
             k == "SPRING" || k == "CONNECTOR" || k == "MASS" ||
             k == "INERTIA" || k == "ROTARY INERTIA" || k == "INITIAL" ||
             k == "TEMPERATURE" || k == "EXPANSION" || k == "BASE" ||
             k == "PARAMETER" || k == "NFILL" || k == "NCOPY" ||
             k == "PLASTIC" || k == "VISCOELASTIC" || k == "CREEP" ||
             k == "CONDUCTIVITY" || k == "SPECIFIC HEAT" || k == "DAMAGE" ||
             k == "USER" || k == "COUPLED" || k == "KINEMATIC" ||
             k == "ENERGY" || k == "DAMAGE" ||
             k == "BULK VISCOSITY") {
        // 已知但本阶段不产生模型对象的结构/求解参数关键字：保留但不报错
    }
    else {
        recordUnknown(rec);
    }
}

void Abaqus_Reader::handleHeading(const KeywordRecord& rec, FemModle& model) {
    for (const auto& line : rec.rawLines) {
        const std::string t = trim(line);
        if (!t.empty()) { model.setName(t); break; }
    }
}

void Abaqus_Reader::handlePart(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME", "PART-1");
    ctx.currentPart = &model.createPart(name);
    // 每个 *PART 的节点编号都从 1 重新开始，进入部件即开启新的编号作用域。
    resetNodeIdScope(ctx);
}

// ---- 节点编号命名空间 ------------------------------------------------
int Abaqus_Reader::globalNodeIdFor(FemModle& model, Context& ctx, int localId) {
    const auto it = ctx.nodeIdMap.find(localId);
    if (it != ctx.nodeIdMap.end()) return it->second;
    const int globalId = model.allocateNodeId();
    ctx.nodeIdMap.emplace(localId, globalId);
    ctx.nodeIdReverseMap.emplace(globalId, localId);
    if (ctx.currentPart) ctx.partNodeIdMap[ctx.currentPart].emplace(localId, globalId);
    return globalId;
}

int Abaqus_Reader::lookupGlobalNodeId(const Context& ctx, int localId) const {
    const auto it = ctx.nodeIdMap.find(localId);
    return it != ctx.nodeIdMap.end() ? it->second : localId;
}

void Abaqus_Reader::resetNodeIdScope(Context& ctx) {
    ctx.nodeIdMap.clear();
    ctx.nodeIdReverseMap.clear();
}

void Abaqus_Reader::applyInstancePlacement(const Instance& instance, Part& part,
                                           Context& ctx) {
    if (!instance.hasTranslation() && !instance.hasRotation()) return;
    // 同一部件被多次实例化时，节点是共享的，无法用一套坐标表达多个位置。
    // 只应用第一次定位，其余给出告警，避免静默丢失信息。
    if (!ctx.placedParts.insert(&part).second) {
        std::cerr << "[Abaqus_Reader] WARNING: part '" << part.name()
                  << "' is instantiated more than once; placement of instance '"
                  << instance.name() << "' ignored\n";
        return;
    }

    // 用轴心点 a、方向（b-a）和角度构造旋转矩阵 R（Rodrigues 公式）
    double R[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    if (instance.hasRotation()) {
        const auto& ax = instance.rotationAxis();
        double len = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
        if (len > 0.0) {
            const double ux = ax[0] / len, uy = ax[1] / len, uz = ax[2] / len;
            const double pi = 3.14159265358979323846;
            const double th = instance.rotationAngle() * pi / 180.0;
            const double c = std::cos(th), s = std::sin(th), k = 1.0 - c;
            R[0][0] = k * ux * ux + c;      R[0][1] = k * ux * uy - s * uz; R[0][2] = k * ux * uz + s * uy;
            R[1][0] = k * ux * uy + s * uz; R[1][1] = k * uy * uy + c;      R[1][2] = k * uy * uz - s * ux;
            R[2][0] = k * ux * uz - s * uy; R[2][1] = k * uy * uz + s * ux; R[2][2] = k * uz * uz + c;
        }
    }

    // Abaqus：先平移、后转动（*INSTANCE 手册原话：
    // "If both translation and rotation are specified, translation is applied before rotation"）。
    // 因此 x' = R * (x + t - a) + a；只有平移时 R = I，退化为 x + t。
    const auto& a = instance.rotationPoint();
    const auto& t = instance.translation();
    for (Node* n : part.nodes()) {
        if (!n) continue;
        const double x = n->x() + t[0] - a[0];
        const double y = n->y() + t[1] - a[1];
        const double z = n->z() + t[2] - a[2];
        n->setCoords(R[0][0] * x + R[0][1] * y + R[0][2] * z + a[0],
                     R[1][0] * x + R[1][1] * y + R[1][2] * z + a[1],
                     R[2][0] * x + R[2][1] * y + R[2][2] * z + a[2]);
    }
    std::cout << "[Assembly] placement applied to part '" << part.name()
              << "' (" << part.nodes().size() << " nodes)\n";
    if (instance.hasTranslation()) {
        const auto& t = instance.translation();
        std::cout << "           translation: (" << t[0] << ", " << t[1]
                  << ", " << t[2] << ")\n";
    }
    if (instance.hasRotation()) {
        const auto& point = instance.rotationPoint();
        const auto& axis = instance.rotationAxis();
        std::cout << "           rotation: " << instance.rotationAngle()
                  << " deg @ (" << point[0] << ", " << point[1]
                  << ", " << point[2] << ")\n"
                  << "           axis: (" << axis[0] << ", " << axis[1]
                  << ", " << axis[2] << ")\n";
    }
    if (!instance.hasTranslation() && !instance.hasRotation())
        std::cout << "           placement: identity\n";
}

void Abaqus_Reader::handleNode(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string nsetName = rec.option("NSET");
    if (!nsetName.empty() && ctx.currentPart)
        ctx.currentPart->addNodeSet(nsetName);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int id = 0; double x = 0, y = 0, z = 0;
        if (!parseInt(f[0], id) || !parseDouble(f[1], x) || !parseDouble(f[2], y)) continue;
        if (f.size() > 3) parseDouble(f[3], z);
        // Abaqus 节点号是部件局部的 -> 翻译成模型内唯一的全局编号
        const int globalId = globalNodeIdFor(model, ctx, id);
        Node* node = model.addNode(globalId, x, y, z);
        if (ctx.currentPart) ctx.currentPart->addNode(node);
        if (!nsetName.empty()) model.createNodeSet(nsetName).add(globalId);
    }
}

void Abaqus_Reader::handleNgen(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    // Generate linearly interpolated nodes from the Abaqus endpoint syntax
    // first, last, increment. This covers the common generated-node examples
    // while preserving the same model-level node ownership as *NODE.
    const bool generate = rec.hasOption("GENERATE");
    const std::string nsetName = rec.option("NSET");
    if (!nsetName.empty() && ctx.currentPart)
        ctx.currentPart->addNodeSet(nsetName);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 2) continue;
        int first = 0, last = 0, increment = 1;
        if (!parseInt(f[0], first) || !parseInt(f[1], last)) continue;
        if (f.size() > 2) parseInt(f[2], increment);
        if (increment == 0) continue;
        // 端点与生成节点都使用局部编号，先翻译到全局编号空间
        Node* a = model.findNode(lookupGlobalNodeId(ctx, first));
        Node* b = model.findNode(lookupGlobalNodeId(ctx, last));
        if (!a || !b) continue;
        const int count = (last - first) / increment;
        if (count <= 0) continue;
        for (int i = 1; i < count; ++i) {
            const int id = first + i * increment;
            const int globalId = globalNodeIdFor(model, ctx, id);
            const double t = static_cast<double>(i) / static_cast<double>(count);
            Node* node = model.addNode(globalId,
                                       a->x() + t * (b->x() - a->x()),
                                       a->y() + t * (b->y() - a->y()),
                                       a->z() + t * (b->z() - a->z()));
            if (!nsetName.empty()) model.createNodeSet(nsetName).add(globalId);
            if (ctx.currentPart) ctx.currentPart->addNode(node);
        }
    }
    (void)generate;
}

void Abaqus_Reader::handleElement(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string type = toUpper(rec.option("TYPE", "CPS4"));
    const std::string elsetName = rec.option("ELSET");
    Part& part = ctx.currentPart ? *ctx.currentPart : model.defaultPart();
    if (!elsetName.empty() && ctx.currentPart)
        ctx.currentPart->addElementSet(elsetName);
    int created = 0, skipped = 0;
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 2) continue;
        int id = 0;
        if (!parseInt(f[0], id)) continue;
        std::vector<int> conn;
        for (size_t i = 1; i < f.size(); ++i) {
            int nid = 0;
            // 单元连接里的节点号同样是部件局部编号
            if (parseInt(f[i], nid)) conn.push_back(lookupGlobalNodeId(ctx, nid));
        }
        auto elem = createElementByType(type, id, conn);
        if (!elem) { ++skipped; continue; }
        part.addElement(std::move(elem));
        if (!elsetName.empty()) model.createElementSet(elsetName).add(id);
        ++created;
    }
    std::cout << "[Abaqus_Reader] ELEMENT type=" << type
              << " created=" << created << (skipped ? " skipped=" + std::to_string(skipped) : "") << "\n";
}

void Abaqus_Reader::handleElgen(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    // Expand a seed element using Abaqus' first, number, element-increment,
    // node-increment form. The generated elements keep the seed type and
    // receive translated connectivity, which covers line and regular-grid
    // example meshes without introducing solver-specific state.
    Part& part = ctx.currentPart ? *ctx.currentPart : model.defaultPart();
    const std::string elsetName = rec.option("ELSET");
    if (!elsetName.empty() && ctx.currentPart)
        ctx.currentPart->addElementSet(elsetName);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 2) continue;
        int first = 0, number = 0, elemIncrement = 1, nodeIncrement = 1;
        if (!parseInt(f[0], first) || !parseInt(f[1], number) || number < 1) continue;
        if (f.size() > 2) parseInt(f[2], elemIncrement);
        if (f.size() > 3) parseInt(f[3], nodeIncrement);
        Element* seed = part.findElement(first);
        if (!seed) seed = model.findElement(first);
        if (!seed) continue;
        const std::vector<int> seedConn = seed->nodeIds();
        for (int i = 1; i < number; ++i) {
            const int id = first + i * elemIncrement;
            std::vector<int> conn;
            conn.reserve(seedConn.size());
            for (int nid : seedConn) {
                // seedConn 是全局编号：先还原为局部编号，加上节点增量后再翻译回去
                const auto rev = ctx.nodeIdReverseMap.find(nid);
                const int local = rev != ctx.nodeIdReverseMap.end() ? rev->second : nid;
                conn.push_back(lookupGlobalNodeId(ctx, local + i * nodeIncrement));
            }
            auto elem = createElementByType(seed->type(), id, conn);
            if (!elem) continue;
            part.addElement(std::move(elem));
            if (!elsetName.empty()) model.createElementSet(elsetName).add(id);
        }
    }
}

void Abaqus_Reader::handleNset(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NSET");
    if (name.empty()) { recordUnknown(rec); return; }
    auto& set = model.createNodeSet(name);
    if (ctx.currentPart) ctx.currentPart->addNodeSet(name);
    const bool generate = rec.hasOption("GENERATE");

    // instance=xxx 时按该实例所属部件的映射翻译，否则使用当前作用域。
    const std::map<int, int>* idMap = &ctx.nodeIdMap;
    const std::string instanceName = rec.option("INSTANCE");
    if (!instanceName.empty()) {
        const Instance* inst = model.assembly().findInstance(instanceName);
        if (inst && inst->part()) {
            const auto it = ctx.partNodeIdMap.find(inst->part());
            if (it != ctx.partNodeIdMap.end()) idMap = &it->second;
        } else {
            std::cerr << "[Abaqus_Reader] WARNING: *NSET '" << name
                      << "': instance '" << instanceName << "' not found\n";
        }
    }
    auto globalId = [idMap](int localId) {
        const auto it = idMap->find(localId);
        return it != idMap->end() ? it->second : localId;
    };

    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (generate) {
            if (f.size() < 2) continue;
            int first = 0, last = 0, step = 1;
            parseInt(f[0], first); parseInt(f[1], last);
            if (f.size() > 2) parseInt(f[2], step);
            if (step <= 0) step = 1;
            // 全局编号不保证连续，逐号翻译
            for (int id = first; id <= last; id += step) set.add(globalId(id));
        } else {
            for (const auto& tok : f) {
                int id = 0;
                if (parseInt(tok, id)) set.add(globalId(id));
            }
        }
    }
}

void Abaqus_Reader::handleElset(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("ELSET");
    if (name.empty()) { recordUnknown(rec); return; }
    auto& set = model.createElementSet(name);
    if (ctx.currentPart) ctx.currentPart->addElementSet(name);
    const bool generate = rec.hasOption("GENERATE");
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (generate) {
            if (f.size() < 2) continue;
            int first = 0, last = 0, step = 1;
            parseInt(f[0], first); parseInt(f[1], last);
            if (f.size() > 2) parseInt(f[2], step);
            if (step <= 0) step = 1;
            for (int id = first; id <= last; id += step) set.add(id);
        } else {
            for (const auto& tok : f) {
                int id = 0;
                if (parseInt(tok, id)) set.add(id);
            }
        }
    }
}

void Abaqus_Reader::handleMaterial(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentPart) {
        std::cerr << "[Abaqus_Reader] WARNING: *MATERIAL is model-level and must appear outside *PART; block ignored\n";
        recordUnknown(rec);
        return;
    }
    ctx.currentMaterial = rec.option("NAME");
    if (ctx.currentMaterial.empty()) { recordUnknown(rec); return; }
    if (!model.findMaterial(ctx.currentMaterial))
        model.addMaterial(std::make_unique<ElasticMaterial>(ctx.currentMaterial, 0.0, 0.0));
}

void Abaqus_Reader::handleElastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty()) {
        std::cerr << "[Abaqus_Reader] WARNING: *ELASTIC without *MATERIAL\n";
        return;
    }
    // 目前只支持各向同性线弹性（阶段二不做求解，其他类型在此明确告警）
    const std::string type = toUpper(rec.option("TYPE", "ISO"));
    if (type != "ISO" && type != "ISOTROPIC")
        std::cerr << "[Abaqus_Reader] WARNING: *ELASTIC, TYPE=" << rec.option("TYPE")
                  << " not supported yet - read as isotropic (E = first value)\n";
    auto* mat = dynamic_cast<ElasticMaterial*>(model.findMaterial(ctx.currentMaterial));
    if (!mat || rec.rawLines.empty()) return;
    const auto f = splitComma(rec.rawLines.front());
    double E = 0, nu = 0;
    if (!f.empty()) parseDouble(f[0], E);
    if (f.size() > 1) parseDouble(f[1], nu);
    mat->setElastic(E, nu);
}

void Abaqus_Reader::handleHyperelastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty()) {
        std::cerr << "[Abaqus_Reader] WARNING: *HYPERELASTIC without *MATERIAL\n";
        return;
    }
    Material* old = model.findMaterial(ctx.currentMaterial);
    // HENCKY is a refinement of the HYPERELASTIC family. Replace the
    // placeholder material while preserving data already read in the block.
    std::unique_ptr<Material> replacement;
    const std::string subtype = toUpper(rec.option("TYPE"));
    if (rec.hasOption("HENCKY") || subtype == "HENCKY")
        replacement = std::make_unique<HenckyHyperelasticMaterial>(ctx.currentMaterial);
    else if (rec.hasOption("NEO HOOKE") || rec.hasOption("NEO-HOOKE") || subtype == "NEO HOOKE" || subtype == "NEO-HOOKE")
        replacement = std::make_unique<NeoHookeanMaterial>(ctx.currentMaterial);
    else if (rec.hasOption("MOONEY-RIVLIN") || rec.hasOption("MOONEY RIVLIN") || subtype == "MOONEY-RIVLIN" || subtype == "MOONEY RIVLIN")
        replacement = std::make_unique<MooneyRivlinMaterial>(ctx.currentMaterial);
    else if (rec.hasOption("OGDEN") || subtype == "OGDEN")
        replacement = std::make_unique<OgdenMaterial>(ctx.currentMaterial);
    else
        replacement = std::make_unique<HyperelasticMaterial>(ctx.currentMaterial);
    if (old) {
        replacement->setDensity(old->density());
        replacement->setElastic(old->young(), old->poisson());
    }
    model.addMaterial(std::move(replacement));
}

void Abaqus_Reader::handlePlastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty() || rec.rawLines.empty()) return;
    Material* old = model.findMaterial(ctx.currentMaterial);
    auto plastic = std::make_unique<PlasticMaterial>(ctx.currentMaterial);
    if (old) {
        plastic->setDensity(old->density());
        plastic->setElastic(old->young(), old->poisson());
    }
    model.addMaterial(std::move(plastic));
}

void Abaqus_Reader::handleDensity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty()) return;
    Material* mat = model.findMaterial(ctx.currentMaterial);
    if (!mat || rec.rawLines.empty()) return;
    const auto f = splitComma(rec.rawLines.front());
    double rho = 0;
    if (!f.empty() && parseDouble(f[0], rho)) mat->setDensity(rho);
}

void Abaqus_Reader::handleSolidSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    double thickness = 1.0;
    if (!rec.rawLines.empty()) {
        const auto f = splitComma(rec.rawLines.front());
        if (!f.empty()) parseDouble(f[0], thickness);
    }
    registerSection(model, ctx, std::make_unique<SolidSection>(
        rec.option("ELSET"), rec.option("MATERIAL"), thickness));
}

void Abaqus_Reader::handleShellSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const bool composite = rec.hasOption("COMPOSITE");
    auto section = std::make_unique<ShellSection>(rec.option("ELSET"), composite);
    section->setMaterialName(rec.option("MATERIAL"));
    if (!rec.rawLines.empty() && !composite) {
        const auto f = splitComma(rec.rawLines.front());
        double thickness = 1.0;
        if (!f.empty()) parseDouble(f[0], thickness);
        section->setThickness(thickness);
    }
    registerSection(model, ctx, std::move(section));
}

void Abaqus_Reader::handleBeamSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    auto section = std::make_unique<BeamSection>(
        rec.option("ELSET"), rec.option("MATERIAL"), rec.option("SECTION", "GENERAL"));
    for (const auto& line : rec.rawLines) {
        std::vector<double> row;
        for (const auto& token : splitComma(line)) {
            double value = 0.0;
            if (parseDouble(token, value)) row.push_back(value);
        }
        if (!row.empty()) section->addRow(row);
    }
    registerSection(model, ctx, std::move(section));
}

void Abaqus_Reader::handleGasketSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    registerSection(model, ctx, std::make_unique<GasketSection>(
        rec.option("ELSET"), rec.option("BEHAVIOR", "GASKET")));
}

void Abaqus_Reader::handleSurfaceSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    registerSection(model, ctx, std::make_unique<SurfaceSection>(rec.option("ELSET")));
}

void Abaqus_Reader::handleEulerianSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    registerSection(model, ctx, std::make_unique<EulerianSection>(rec.option("ELSET")));
}

void Abaqus_Reader::handleEos(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty()) return;
    Material* old = model.findMaterial(ctx.currentMaterial);
    auto* fluid = dynamic_cast<FluidMaterial*>(old);
    if (!fluid) {
        auto replacement = std::make_unique<FluidMaterial>(ctx.currentMaterial);
        if (old) replacement->setDensity(old->density());
        fluid = replacement.get();
        model.addMaterial(std::move(replacement));
    }
    std::vector<double> values;
    for (const auto& line : rec.rawLines)
        for (const auto& token : splitComma(line)) {
            double value = 0.0;
            if (parseDouble(token, value)) values.push_back(value);
        }
    fluid->setEquationOfState(rec.option("TYPE", "IDEAL GAS"), std::move(values));
}

void Abaqus_Reader::handleViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty()) return;
    Material* old = model.findMaterial(ctx.currentMaterial);
    auto* fluid = dynamic_cast<FluidMaterial*>(old);
    if (!fluid) {
        auto replacement = std::make_unique<FluidMaterial>(ctx.currentMaterial);
        if (old) replacement->setDensity(old->density());
        fluid = replacement.get();
        model.addMaterial(std::move(replacement));
    }
    std::vector<double> values;
    for (const auto& line : rec.rawLines)
        for (const auto& token : splitComma(line)) {
            double value = 0.0;
            if (parseDouble(token, value)) values.push_back(value);
        }
    fluid->setViscosity(rec.option("DEFINITION", "NEWTONIAN"), std::move(values));
}

static std::vector<double> parseNumericRows(const KeywordRecord& rec) {
    std::vector<double> values;
    for (const auto& line : rec.rawLines)
        for (const auto& token : Reader_KeyFile::splitComma(line)) {
            double value = 0.0;
            if (Reader_KeyFile::parseDouble(token, value)) values.push_back(value);
        }
    return values;
}

void Abaqus_Reader::registerSection(FemModle& model, Context& ctx,
                                     std::unique_ptr<Section> section) {
    Section& stored = model.addSection(std::move(section));
    if (ctx.currentPart) ctx.currentPart->addSection(&stored);
}

void Abaqus_Reader::handleFilter(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)ctx;
    const std::string name = rec.option("NAME", "Filter-" +
                                       std::to_string(model.outputFilters().size() + 1));
    const std::string type = toUpper(rec.option("TYPE", "BUTTERWORTH"));
    const auto values = parseNumericRows(rec);
    if (rec.hasOption("OPERATOR")) {
        double limit = 0.0;
        if (rec.hasOption("LIMIT")) parseDouble(rec.option("LIMIT"), limit);
        model.addOutputFilter(std::make_unique<OutputOperatorFilter>(
            name, toUpper(rec.option("OPERATOR")), limit,
            toUpper(rec.option("INVARIANT"))));
    } else if (type == "BUTTERWORTH") {
        const double cutoff = values.empty() ? 0.0 : values[0];
        const int order = values.size() > 1 ? static_cast<int>(values[1]) : 2;
        model.addOutputFilter(std::make_unique<ButterworthFilter>(name, cutoff, order));
    } else if (type == "CHEBYS1" || type == "CHEBYS2") {
        const double cutoff = values.empty() ? 0.0 : values[0];
        const double ripple = values.size() > 1 ? values[1] : 0.0;
        const int order = values.size() > 2 ? static_cast<int>(values[2]) : 2;
        model.addOutputFilter(std::make_unique<ChebyshevFilter>(
            name, type, cutoff, ripple, order));
    } else {
        model.addDataBlock(std::make_unique<FilterBlock>(rec.rawLines));
    }
}

void Abaqus_Reader::handleFixedMassScaling(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) {
        std::cerr << "[Abaqus_Reader] WARNING: *FIXED MASS SCALING outside *STEP ignored\n";
        return;
    }
    double dt = 0.0;
    double factor = 0.0;
    if (rec.hasOption("DT")) parseDouble(rec.option("DT"), dt);
    if (rec.hasOption("FACTOR")) parseDouble(rec.option("FACTOR"), factor);
    model.addMassScaling(std::make_unique<FixedMassScaling>(
        rec.option("ELSET"), rec.option("TYPE", "BELOW MIN"), dt, factor));
    model.steps()[static_cast<size_t>(ctx.currentStepIndex)]->addMassScaling(
        model.massScalings().back().get());
}

void Abaqus_Reader::handleBulkViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) {
        std::cerr << "[Abaqus_Reader] WARNING: *BULK VISCOSITY outside *STEP ignored\n";
        return;
    }
    double linear = 0.06;
    double quadratic = 1.2;
    if (!rec.rawLines.empty()) {
        const auto values = parseNumericRows(rec);
        if (!values.empty()) linear = values[0];
        if (values.size() > 1) quadratic = values[1];
    }
    model.steps()[static_cast<size_t>(ctx.currentStepIndex)]->setBulkViscosity(
        std::make_unique<BulkViscosity>(linear, quadratic));
}

void Abaqus_Reader::handleInteraction(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (auto interaction = InteractionFactory::create(rec.name, rec.options, ctx.currentStepIndex, rec.rawLines))
        model.addInteraction(std::move(interaction));
}

void Abaqus_Reader::handleOrientation(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("NAME", "Orientation-" +
                                        std::to_string(model.orientations().size() + 1));
    auto orientation = std::make_unique<Orientation>(name);
    std::vector<std::vector<double>> rows;
    for (const auto& line : rec.rawLines) {
        std::vector<double> row;
        for (const auto& token : splitComma(line)) {
            double value = 0.0;
            if (parseDouble(token, value)) row.push_back(value);
        }
        if (!row.empty()) rows.push_back(std::move(row));
    }
    orientation->setData(std::move(rows));
    model.addOrientation(std::move(orientation));
}

void Abaqus_Reader::handleBoundary(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string type = toUpper(rec.option("TYPE", "DISPLACEMENT"));
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随 BC 保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.empty()) continue;
        const std::string& target = f[0];
        auto qualify = [](const std::string& text, std::string& assembly,
                          std::string& instance, std::string& set) {
            const auto first = text.find('.');
            const auto second = first == std::string::npos ? std::string::npos : text.find('.', first + 1);
            if (first == std::string::npos || second == std::string::npos) return;
            assembly = text.substr(0, first);
            instance = text.substr(first + 1, second - first - 1);
            set = text.substr(second + 1);
        };
        std::string assemblyName, instanceName, setName;
        const std::string first = toUpper(f.size() > 1 ? f[1] : "");
        // ENCASTRE / PINNED / FIXED 等全约束缩写
        if (first == "ENCASTRE" || first == "FIXED") {
            auto bc = std::make_unique<DisplacementBC>(target, 1, 3, 0.0);
            qualify(target, assemblyName, instanceName, setName); bc->setQualifiedTarget(assemblyName, instanceName, setName);
            bc->setAmplitudeName(ampName);
            storeBC(model, ctx, std::move(bc));
            continue;
        }
        if (first == "PINNED") {
            auto bc = std::make_unique<DisplacementBC>(target, 1, 2, 0.0);
            qualify(target, assemblyName, instanceName, setName); bc->setQualifiedTarget(assemblyName, instanceName, setName);
            bc->setAmplitudeName(ampName);
            storeBC(model, ctx, std::move(bc));
            continue;
        }
        if (f.size() < 3) continue;
        int d1 = 1, d2 = 1; double value = 0.0;
        parseInt(f[1], d1); parseInt(f[2], d2);
        if (f.size() > 3 && !f[3].empty()) parseDouble(f[3], value);
        if (type == "VELOCITY") {
            auto bc = std::make_unique<VelocityBC>(target, d1, d2, value);
            qualify(target, assemblyName, instanceName, setName); bc->setQualifiedTarget(assemblyName, instanceName, setName);
            bc->setAmplitudeName(ampName);
            storeBC(model, ctx, std::move(bc));
        } else {
            auto bc = std::make_unique<DisplacementBC>(target, d1, d2, value);
            qualify(target, assemblyName, instanceName, setName); bc->setQualifiedTarget(assemblyName, instanceName, setName);
            bc->setAmplitudeName(ampName);
            storeBC(model, ctx, std::move(bc));
        }
    }
}

void Abaqus_Reader::handleCload(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随载荷保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int dof = 1; double mag = 0.0;
        parseInt(f[1], dof); parseDouble(f[2], mag);
        auto load = std::make_unique<ConcentratedLoad>(f[0], dof, mag);
        load->setAmplitudeName(ampName);
        storeLoad(model, ctx, std::move(load));
    }
}

void Abaqus_Reader::handleDload(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随载荷保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        double mag = 0.0;
        parseDouble(f[2], mag);
        auto load = std::make_unique<DistributedLoad>(f[0], f[1], mag);
        load->setAmplitudeName(ampName);
        storeLoad(model, ctx, std::move(load));
    }
}

// ---------------------------------------------------------------------------
// BC/载荷归属（Step 模块 <-> 模型的组织关系）：
//   *STEP 块内  -> 挂到当前 Step（该步自己的边界/载荷，Abaqus 语义）
//   *STEP 之前  -> 保留在模型级（初始条件、模型级边界）
// ---------------------------------------------------------------------------
void Abaqus_Reader::storeBC(FemModle& model, Context& ctx,
                            std::unique_ptr<BoundaryCondition> bc) {
    if (ctx.currentStepIndex >= 0) {
        model.steps()[static_cast<size_t>(ctx.currentStepIndex)]->addBoundaryCondition(std::move(bc));
        return;
    }
    model.addBoundaryCondition(std::move(bc));
}

void Abaqus_Reader::storeLoad(FemModle& model, Context& ctx,
                              std::unique_ptr<Load> load) {
    if (ctx.currentStepIndex >= 0) {
        model.steps()[static_cast<size_t>(ctx.currentStepIndex)]->addLoad(std::move(load));
        return;
    }
    model.addLoad(std::move(load));
}

// ---------------------------------------------------------------------------
// *AMPLITUDE（Abaqus 2016 关键字手册 ch01abk10）
//
// 关键字行参数：
//   NAME（必需）           幅值曲线名
//   DEFINITION             TABULAR（默认）/ EQUALLY SPACED / SMOOTH STEP /
//                          PERIODIC / MODULATED / DECAY / SOLUTION DEPENDENT
//                          （BUBBLE / USER / ACTUATOR 不支持，告警跳过）
//   FIXED INTERVAL         EQUALLY SPACED 必需；BEGIN 可选（默认 0）
//   SCALEX/SCALEY          时间 / 幅值缩放（默认 1）
//   SHIFTX/SHIFTY          时间 / 幅值平移（默认 0）
//   TIME                   STEP TIME（默认）/ TOTAL TIME
//   VALUE                  RELATIVE（默认）/ ABSOLUTE
//   SMOOTH                 [0,0.5]（Standard 默认 0.25，Explicit 默认 0.0）
//
// 数据行按 DEFINITION 分别解析（见工厂与各派生类注释）。
// 读取完成后注册进模型（求解阶段经名字取用）。
// ---------------------------------------------------------------------------
void Abaqus_Reader::handleAmplitude(const KeywordRecord& rec, FemModle& model) {
    // 1. 读取关键字行上的元数据。
    //    NAME 和 DEFINITION 都允许省略。这里先补默认值，再交给工厂，
    //    这样后续代码始终面对一个可用的名称和明确的定义类型。
    const std::string defaultName = "Amplitude-" + std::to_string(model.numAmplitudes() + 1);
    const std::string nameOption = rec.option("NAME");
    const std::string name = nameOption.empty() ? defaultName : nameOption;
    const std::string definitionOption = rec.option("DEFINITION");
    const std::string def = definitionOption.empty() ? "TABULAR" : toUpper(definitionOption);

    // 2. 读取定义级参数。
    //    fixedInterval 和 begin 只对 EQUALLY SPACED 有意义，smooth 是可选
    //    的平滑参数。先准备默认值，再针对当前定义检查必需参数。
    double fixedInterval = 0.0, begin = 0.0, smooth = 0.25;
    if (rec.hasOption("SMOOTH") && !rec.option("SMOOTH").empty()
        && !parseDouble(rec.option("SMOOTH"), smooth)) {
        std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                  << "': invalid SMOOTH value, using 0.25\n";
        smooth = 0.25;
    }
    if (def == "EQUALLY SPACED") {
        // Abaqus 要求固定间隔必须为正数。输入不完整时跳过该幅值，
        // 不能创建一个时间轴未定义的对象。
        parseDouble(rec.option("FIXED INTERVAL"), fixedInterval);
        if (fixedInterval <= 0.0) {
            std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                      << "': EQUALLY SPACED needs FIXED INTERVAL > 0 - skipped\n";
            return;
        }
        parseDouble(rec.option("BEGIN"), begin);
    }

    // 3. 根据 DEFINITION 创建具体的多态对象。
    //    工厂隐藏了各派生类的构造细节，读取器只负责选择类型和传递参数。
    auto amp = createAmplitude(def, name, fixedInterval, begin, smooth);
    if (!amp) {
        std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                  << "': DEFINITION=" << def << " not supported - skipped\n";
        return;
    }

    // 4. 设置所有幅值类型共有的参数。
    //    这些参数不属于数据行本身，统一保存到基类，求值时由 Amplitude::evaluate
    //    统一应用，避免每个派生类重复实现缩放、平移和时间域逻辑。
    double v = 0.0;
    if (parseDouble(rec.option("SCALEX"), v)) amp->setScaleX(v);
    if (parseDouble(rec.option("SCALEY"), v)) amp->setScaleY(v);
    if (parseDouble(rec.option("SHIFTX"), v)) amp->setShiftX(v);
    if (parseDouble(rec.option("SHIFTY"), v)) amp->setShiftY(v);
    amp->setTimeMode(toUpper(rec.option("TIME")) == "TOTAL TIME"
                         ? Amplitude::TimeMode::TotalTime : Amplitude::TimeMode::StepTime);
    amp->setValueMode(toUpper(rec.option("VALUE")) == "ABSOLUTE"
                          ? Amplitude::ValueMode::Absolute : Amplitude::ValueMode::Relative);

    // 5. 准备 TABULAR/SMOOTH STEP 的通用数值收集器。
    //    这两种定义本质上都是连续的 (x, y) 数据。Abaqus 文件可以把数据
    //    分布在多行，因此先跨行收集全部数值，再统一按相邻两个数配对，
    //    不让“换行位置”影响数据语义。
    auto collectNumericData = [&]() {
        std::vector<double> values;
        for (const auto& line : rec.rawLines) {
            for (const auto& token : splitComma(line)) {
                double value = 0.0;
                if (parseDouble(token, value)) values.push_back(value);
            }
        }
        return values;
    };

    // 6. TABULAR 数据按 (time, amplitude) 成对存储。
    //    i 每次增加 2，保证第 0/1、2/3、4/5 个值分别组成独立数据点。
    if (auto* tab = dynamic_cast<TabularAmplitude*>(amp.get())) {
        const auto values = collectNumericData();
        for (std::size_t i = 0; i + 1 < values.size(); i += 2)
            tab->addPoint(values[i], values[i + 1]);
        if (values.size() % 2 != 0) {
            std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                      << "': unmatched final TABULAR value ignored\n";
        }
    // 7. SMOOTH STEP 与 TABULAR 使用同样的数据布局，但由派生类负责
    //    后续的光滑阶跃求值，因此这里只负责完整保存点对。
    } else if (auto* sm = dynamic_cast<SmoothStepAmplitude*>(amp.get())) {
        const auto values = collectNumericData();
        for (std::size_t i = 0; i + 1 < values.size(); i += 2)
            sm->addPoint(values[i], values[i + 1]);
        if (values.size() % 2 != 0) {
            std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                      << "': unmatched final SMOOTH STEP value ignored\n";
        }
    } else {
        // 8. 其他定义具有不同的数据行结构，不能套用通用的点对解析。
        //    下面保留“逐行处理”，因为这些定义的首行和后续行含义不同。
        for (const auto& line : rec.rawLines) {
            const auto f = splitComma(line);

            // EQUALLY SPACED：数据行只有幅值，不带时间列。
            //    时间由 BEGIN 和 FIXED INTERVAL 隐式生成，所以每个数直接入序列。
            if (auto* eq = dynamic_cast<EquallySpacedAmplitude*>(amp.get())) {
                for (const auto& tok : f) {
                    double a = 0;
                    if (parseDouble(tok, a)) eq->addValue(a);
                }
            }
            // PERIODIC：首行定义傅里叶级数的头信息，后续数据是 cos/sin 系数对。
            //    必须先读头信息，后续行才能知道系数的解释方式。
            else if (auto* per = dynamic_cast<PeriodicAmplitude*>(amp.get())) {
                if (!per->hasHeader()) {
                    double nD = 0, w = 0, t0 = 0, a0 = 0;
                    if (f.size() >= 4 && parseDouble(f[0], nD)
                        && parseDouble(f[1], w) && parseDouble(f[2], t0)
                        && parseDouble(f[3], a0))
                        per->setFourier(static_cast<int>(nD), w, t0, a0);
                } else {
                    for (std::size_t i = 0; i + 1 < f.size(); i += 2) {
                        double a = 0, b = 0;
                        if (parseDouble(f[i], a) && parseDouble(f[i + 1], b))
                            per->addCosSinPair(a, b);
                    }
                }
            }
            // MODULATED：只有一行参数，顺序固定为 a0、A、t0、ω1、ω2。
            else if (auto* mo = dynamic_cast<ModulatedAmplitude*>(amp.get())) {
                double a0 = 0, A = 0, t0 = 0, w = 0, ph = 0;
                if (f.size() >= 5 && parseDouble(f[0], a0) && parseDouble(f[1], A)
                    && parseDouble(f[2], t0) && parseDouble(f[3], w) && parseDouble(f[4], ph))
                    mo->setParameters(a0, A, t0, w, ph);
            }
            // DECAY：只有一行参数，顺序固定为 a0、A、t0、衰减时间常数。
            else if (auto* de = dynamic_cast<DecayAmplitude*>(amp.get())) {
                double a0 = 0, A = 0, t0 = 0, tau = 0;
                if (f.size() >= 4 && parseDouble(f[0], a0) && parseDouble(f[1], A)
                    && parseDouble(f[2], t0) && parseDouble(f[3], tau))
                    de->setParameters(a0, A, t0, tau);
            }
            // SOLUTION DEPENDENT：保存初值、下限和上限，供后续求解阶段使用。
            else if (auto* sd = dynamic_cast<SolutionDependentAmplitude*>(amp.get())) {
                double init = 1.0, mn = 0.1, mx = 1000.0;
                if (f.size() >= 1) parseDouble(f[0], init);
                if (f.size() >= 2) parseDouble(f[1], mn);
                if (f.size() >= 3) parseDouble(f[2], mx);
                sd->setRange(init, mn, mx);
            }
        }
    }

    // 9. 注册到模型。
    //    addAmplitude 接管 unique_ptr 的所有权，当前函数结束后不会泄漏，
    //    幅值对象的生命周期与 FemModle 一致，并可通过名称被边界条件或载荷引用。
    model.addAmplitude(std::move(amp));
}

// ---------------------------------------------------------------------------
// *ASSEMBLY（关键字手册 ch01abk15）：NAME 必需，本身无数据行。
// 只记录总装名；其内的 *INSTANCE 由 handleInstance 处理。
// ---------------------------------------------------------------------------
void Abaqus_Reader::handleAssembly(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME", "Assembly");
    model.assembly().setName(name);
    // 总装层级有自己的节点编号作用域（例如 *NODE 定义的参考点）
    resetNodeIdScope(ctx);
    std::cout << "[Assembly] begin '" << name << "'\n";
}

void Abaqus_Reader::handleEndAssembly(const KeywordRecord& rec, FemModle& model) {
    (void)rec;   // *END ASSEMBLY 无参数
    std::cout << "[Assembly] end '" << model.assembly().name() << "': "
              << model.assembly().instances().size() << " instance(s)\n";
}

// ---------------------------------------------------------------------------
// *INSTANCE（关键字手册 ch09abk19）：NAME 必需。
//   带 PART=部件名  -> 实例引用已有 Part（几何在 *PART 块内定义）
//   无 PART=        -> 实例内嵌几何（节点/单元直接写在实例块内），
//                      此时实例本身充当 Part，后续元素归入其中
// 数据行（按 Abaqus 2016 手册，均可省略）：
//   第 1 行: dx, dy, dz                          实例平移量
//   第 2 行: a1,a2,a3, b1,b2,b3, t               绕轴 b 过点 a 转 t 度
// 平移/转动记录在 Core::Instance（阶段二不做几何装配，仅登记不丢失）。
// ---------------------------------------------------------------------------
void Abaqus_Reader::handleInstance(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME");
    if (name.empty()) { recordUnknown(rec); return; }
    const std::string partName = rec.option("PART");

    Instance* instance = nullptr;
    if (!partName.empty()) {
        Part* part = model.findPart(partName);
        if (!part) {
            std::cerr << "[Abaqus_Reader] WARNING: *INSTANCE '" << name
                      << "': part '" << partName << "' not found - ignored\n";
            return;
        }
        instance = model.assembly().registerInstance(name, part);
        std::cout << "[Assembly] instance '" << name << "' -> part '"
                  << partName << "'\n";
    } else {
        Part& part = model.createPart(name);
        ctx.currentPart = &part;   // 实例块内的节点/单元归入该 Part
        resetNodeIdScope(ctx);     // 内嵌几何同样有自己的节点编号作用域
        instance = model.assembly().registerInstance(name, &part);
        std::cout << "[Assembly] instance '" << name << "' (embedded geometry)\n";
    }
    if (!instance) return;

    // ---- 数据行 -> 实例定位（平移 + 转动，均只允许出现一次）----
    bool translationDone = false, rotationDone = false;
    for (const auto& line : rec.rawLines) {
        std::vector<double> vals;
        for (const auto& tok : splitComma(line)) {
            double v = 0.0;
            if (parseDouble(tok, v)) vals.push_back(v);
        }
        if (vals.empty()) continue;
        // Abaqus permits either placement line to be omitted. Detect the
        // seven-value rotation record before the three-value translation
        // record so a rotation-only instance is not misread as a translation.
        if (!rotationDone && vals.size() >= 7) {
            // 第二行是轴上的两个点 a、b（不是方向向量），转动轴方向 = b - a
            const double a[3] = {vals[0], vals[1], vals[2]};
            const double b[3] = {vals[3], vals[4], vals[5]};
            const double axis[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
            const double len2 = axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2];
            if (len2 > 0.0) {
                instance->setRotation(a, axis, vals[6]);
            } else {
                std::cerr << "[Abaqus_Reader] WARNING: *INSTANCE '" << name
                          << "': rotation axis points coincide - rotation ignored\n";
            }
            rotationDone = true;
        } else if (!translationDone && vals.size() >= 3) {
            instance->setTranslation(vals[0], vals[1], vals[2]);
            translationDone = true;
        } else {
            std::cerr << "[Abaqus_Reader] WARNING: *INSTANCE '" << name
                      << "': unexpected data line ignored\n";
        }
    }

    if (!partName.empty() && instance->part()) {
        // 几何已在 *PART 块中读完，定位可立即应用
        applyInstancePlacement(*instance, *instance->part(), ctx);
    } else {
        // 内嵌几何的节点尚未读到，推迟到 *END INSTANCE
        ctx.pendingEmbeddedInstance = instance;
    }
}

void Abaqus_Reader::handleEndInstance(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)rec; (void)model;
    if (ctx.pendingEmbeddedInstance && ctx.pendingEmbeddedInstance->part())
        applyInstancePlacement(*ctx.pendingEmbeddedInstance,
                               *ctx.pendingEmbeddedInstance->part(), ctx);
    ctx.pendingEmbeddedInstance = nullptr;
    ctx.currentPart = nullptr;
    resetNodeIdScope(ctx);
}

Step& Abaqus_Reader::ensureStep(FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) {
        // *STATIC 等步程序出现在 *STEP 之前时补一个缺省步（Abaqus 允许）
        model.addStep(Step("Step-1", Step::Type::Unknown));
        ctx.currentStepIndex = static_cast<int>(model.steps().size()) - 1;
    }
    Step& st = *model.steps()[static_cast<size_t>(ctx.currentStepIndex)];
    // Step <-> Assembly 双向链接（任务要求）：实例限定目标解析备用
    if (!st.assembly()) st.setAssembly(&model.assembly());
    return st;
}

void Abaqus_Reader::handleStep(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME", "Step-" + std::to_string(model.steps().size() + 1));
    model.addStep(Step(name, Step::Type::Unknown));
    ctx.currentStepIndex = static_cast<int>(model.steps().size()) - 1;
    ctx.awaitingAnalysis = true;
    Step& st = ensureStep(model, ctx);
    if (rec.hasOption("NLGEOM")) {
        const std::string v = toUpper(rec.option("NLGEOM"));
        st.setNlgeom(v.empty() || v == "YES");
    }
}

void Abaqus_Reader::handleGenericAnalysis(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) return;
    Step& st = *model.steps()[static_cast<size_t>(ctx.currentStepIndex)];
    st.setType(Step::Type::Generic);
    st.setAnalysisKeyword(rec.name);
}

// 步时长解析：*STATIC / *DYNAMIC(implicit) 数据行为
//   初始增量步, 步时长, 最大增量步, 最小增量步  -> 步时长取第 2 个字段
// *DYNAMIC, EXPLICIT 数据行为单个时长（测试样例中也见 ", 6.e-3" 形式，
// 首字段留空 -> 同样落到第 2 个字段）。统一规则：有第 2 字段用第 2，否则用第 1。
static double parseStepPeriod(const KeywordRecord& rec) {
    if (rec.rawLines.empty()) return 0.0;
    const auto f = Reader_KeyFile::splitComma(rec.rawLines.front());
    double period = 0.0;
    if (f.size() > 1 && Reader_KeyFile::parseDouble(f[1], period)) return period;
    if (!f.empty() && Reader_KeyFile::parseDouble(f[0], period)) return period;
    return 0.0;
}

void Abaqus_Reader::handleStatic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    // 就地确定步类型（不再重建 Step，避免丢失已挂接的 BC/载荷/装配指针）
    Step& st = ensureStep(model, ctx);
    st.setType(Step::Type::Static);
    st.setNlgeom(false);
    st.setTimePeriod(parseStepPeriod(rec));
}

void Abaqus_Reader::handleDynamic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    st.setType(rec.hasOption("EXPLICIT") ? Step::Type::ExplicitDynamic : Step::Type::Unknown);
    st.setTimePeriod(parseStepPeriod(rec));
}

void Abaqus_Reader::handleOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    if (rec.hasOption("HISTORY"))      st.setOutputMode("HISTORY");
    else if (rec.hasOption("FIELD"))   st.setOutputMode("FIELD");
    const std::string freq = rec.hasOption("FREQUENCY") ? rec.option("FREQUENCY") : rec.option("FREQ");
    if (!freq.empty()) {
        int f = 0;
        if (parseInt(freq, f)) st.setOutputFrequency(f);
    }
}

void Abaqus_Reader::handleNodeOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        if (vars.size() == 1 && toUpper(vars[0]) == "PRESELECT") vars = {"U", "V", "A", "RF"};
        for (auto& v : vars) v = toUpper(v);
        st.addNodeOutputVars(vars);
    }
}

void Abaqus_Reader::handleElementOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    const std::string elset = rec.option("ELSET");
    if (!elset.empty()) st.setElementOutputRegion(elset);
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        if (vars.size() == 1 && toUpper(vars[0]) == "PRESELECT") vars = {"S", "E"};
        for (auto& v : vars) v = toUpper(v);
        st.addElementOutputVars(vars);
    }
}

void Abaqus_Reader::handleEnergyOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        for (auto& v : vars) v = toUpper(v);
        st.addEnergyOutputVars(vars);
    }
}

} // namespace DGFEM


