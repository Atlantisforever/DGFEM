#include "Abaqus_Reader.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Part.h"
#include "../Core/Element.h"
#include "../Core/Section.h"
#include "../Core/Material.h"
#include "../EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.h"
#include "../EngineModle/FEMModel/section/SolidSection.h"
#include "../EngineModle/FEMModel/section/ShellSection.h"
#include "../EngineModle/FEMModel/section/BeamSection.h"
#include "../EngineModle/FEMModel/tool/Amplitude/Amplitudes.h"
#include "../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../EngineModle/FEMModel/Boundary/Load.h"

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
    while (std::getline(in, line)) {
        // 去掉行尾 \r 与首尾空白
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::string t = trim(line);
        if (t.empty() || isCommentLine(t)) continue;
        if (isKeywordLine(t))
            records.push_back(parseKeywordLine(t));
        else if (!records.empty())
            records.back().rawLines.push_back(t);
        else
            std::cerr << "[Abaqus_Reader] WARNING: data line before any keyword ignored: " << t << "\n";
    }

    // 第二遍：按 Abaqus 出现顺序处理
    Context ctx;
    for (const auto& rec : records)
        processKeyword(rec, model, ctx);

    model.finalizeElements();
    model.assembleLumpedMass();

    // 幅值引用校验：*BOUNDARY/*CLOAD/*DLOAD 的 AMPLITUDE= 引用必须已有定义
    for (const auto& bc : model.boundaryConditions()) {
        const std::string& an = bc->amplitudeName();
        if (!an.empty() && !model.findAmplitude(an))
            std::cerr << "[Abaqus_Reader] WARNING: amplitude '" << an
                      << "' referenced by *BOUNDARY on '" << bc->target() << "' is not defined\n";
    }
    for (const auto& ld : model.loads()) {
        const std::string& an = ld->amplitudeName();
        if (!an.empty() && !model.findAmplitude(an))
            std::cerr << "[Abaqus_Reader] WARNING: amplitude '" << an
                      << "' referenced by " << ld->kind() << " on '" << ld->target()
                      << "' is not defined\n";
    }
    return true;
}

void Abaqus_Reader::processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string& k = rec.name;
    if      (k == "HEADING")        handleHeading(rec, model);
    else if (k == "PART")           handlePart(rec, model, ctx);
    else if (k == "NODE")           handleNode(rec, model);
    else if (k == "ELEMENT")        handleElement(rec, model, ctx);
    else if (k == "NSET")           handleNset(rec, model);
    else if (k == "ELSET")          handleElset(rec, model);
    else if (k == "MATERIAL")       handleMaterial(rec, model, ctx);
    else if (k == "ELASTIC")        handleElastic(rec, model, ctx);
    else if (k == "DENSITY")        handleDensity(rec, model, ctx);
    else if (k == "SOLID SECTION")  handleSolidSection(rec, model);
    else if (k == "SHELL SECTION")  handleShellSection(rec, model);
    else if (k == "BEAM SECTION")   handleBeamSection(rec, model);
    else if (k == "BOUNDARY")       handleBoundary(rec, model, ctx);
    else if (k == "CLOAD")          handleCload(rec, model, ctx);
    else if (k == "DLOAD")          handleDload(rec, model, ctx);
    else if (k == "AMPLITUDE")      handleAmplitude(rec, model);
    else if (k == "ASSEMBLY")       handleAssembly(rec, model);
    else if (k == "END ASSEMBLY")   handleEndAssembly(rec, model);
    else if (k == "INSTANCE")       handleInstance(rec, model, ctx);
    else if (k == "END INSTANCE")   handleEndInstance(rec, model, ctx);
    else if (k == "STEP")           handleStep(rec, model, ctx);
    else if (k == "STATIC")         handleStatic(rec, model, ctx);
    else if (k == "DYNAMIC")        handleDynamic(rec, model, ctx);
    else if (k == "OUTPUT")         handleOutput(rec, model, ctx);
    else if (k == "NODE OUTPUT")    handleNodeOutput(rec, model, ctx);
    else if (k == "ELEMENT OUTPUT") handleElementOutput(rec, model, ctx);
    else if (k == "END PART")       ctx.currentPart = nullptr;
    else if (k == "END STEP" || k == "PREPRINT" || k == "RESTART" ||
             k == "NODE FILE" || k == "EL FILE" || k == "BULK VISCOSITY") {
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
}

void Abaqus_Reader::handleNode(const KeywordRecord& rec, FemModle& model) {
    const std::string nsetName = rec.option("NSET");
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int id = 0; double x = 0, y = 0, z = 0;
        if (!parseInt(f[0], id) || !parseDouble(f[1], x) || !parseDouble(f[2], y)) continue;
        if (f.size() > 3) parseDouble(f[3], z);
        model.addNode(id, x, y, z);
        if (!nsetName.empty()) model.createNodeSet(nsetName).add(id);
    }
}

void Abaqus_Reader::handleElement(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string type = toUpper(rec.option("TYPE", "CPS4"));
    const std::string elsetName = rec.option("ELSET");
    Part& part = ctx.currentPart ? *ctx.currentPart : model.defaultPart();
    int created = 0, skipped = 0;
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 2) continue;
        int id = 0;
        if (!parseInt(f[0], id)) continue;
        std::vector<int> conn;
        for (size_t i = 1; i < f.size(); ++i) {
            int nid = 0;
            if (parseInt(f[i], nid)) conn.push_back(nid);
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

void Abaqus_Reader::handleNset(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("NSET");
    if (name.empty()) { recordUnknown(rec); return; }
    auto& set = model.createNodeSet(name);
    const bool generate = rec.hasOption("GENERATE");
    // 支持 instance=xxx：本阶段模型节点全局编号，直接按 id 收集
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

void Abaqus_Reader::handleElset(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("ELSET");
    if (name.empty()) { recordUnknown(rec); return; }
    auto& set = model.createElementSet(name);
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
    auto* mat = dynamic_cast<ElasticMaterial*>(model.findMaterial(ctx.currentMaterial));
    if (!mat || rec.rawLines.empty()) return;
    const auto f = splitComma(rec.rawLines.front());
    double E = 0, nu = 0;
    if (!f.empty()) parseDouble(f[0], E);
    if (f.size() > 1) parseDouble(f[1], nu);
    mat->setElastic(E, nu);
}

void Abaqus_Reader::handleDensity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentMaterial.empty()) return;
    Material* mat = model.findMaterial(ctx.currentMaterial);
    if (!mat || rec.rawLines.empty()) return;
    const auto f = splitComma(rec.rawLines.front());
    double rho = 0;
    if (!f.empty() && parseDouble(f[0], rho)) mat->setDensity(rho);
}

void Abaqus_Reader::handleSolidSection(const KeywordRecord& rec, FemModle& model) {
    const std::string elset = rec.option("ELSET");
    const std::string matName = rec.option("MATERIAL");
    double thickness = 1.0;
    if (!rec.rawLines.empty()) {
        const auto f = splitComma(rec.rawLines.front());
        if (!f.empty()) parseDouble(f[0], thickness);
    }
    model.addSection(std::make_unique<SolidSection>(elset, matName, thickness));
}

void Abaqus_Reader::handleShellSection(const KeywordRecord& rec, FemModle& model) {
    const std::string elset = rec.option("ELSET");
    const std::string matName = rec.option("MATERIAL");
    const bool composite = rec.hasOption("COMPOSITE");
    auto sec = std::make_unique<ShellSection>(elset, composite);
    if (!matName.empty()) sec->setMaterialName(matName);
    if (rec.hasOption("OFFSET")) {
        double off = 0.0;
        if (parseDouble(rec.option("OFFSET"), off)) sec->setOffset(off);
    }
    if (rec.hasOption("ORIENTATION")) sec->setOrientation(rec.option("ORIENTATION"));
    if (composite) {
        for (const auto& line : rec.rawLines) {
            const auto f = splitComma(line);
            if (f.size() < 2) continue;
            double t = 0; int ng = 0;
            parseDouble(f[0], t); parseInt(f[1], ng);
            std::string m = f.size() > 2 ? f[2] : matName;
            double ang = 0.0; if (f.size() > 3) parseDouble(f[3], ang);
            std::string ply = f.size() > 4 ? f[4] : std::string();
            sec->addLayer(t, ng, m, ang, ply);
        }
    } else if (!rec.rawLines.empty()) {
        const auto f = splitComma(rec.rawLines.front());
        double t = 1.0;
        if (!f.empty()) parseDouble(f[0], t);
        sec->setThickness(t);
    }
    model.addSection(std::move(sec));
}

void Abaqus_Reader::handleBeamSection(const KeywordRecord& rec, FemModle& model) {
    const std::string elset = rec.option("ELSET");
    const std::string matName = rec.option("MATERIAL");
    const std::string shape = rec.option("SECTION", "GENERAL");
    auto sec = std::make_unique<BeamSection>(elset, matName, shape);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        std::vector<double> row;
        for (const auto& tok : f) { double v = 0; if (parseDouble(tok, v)) row.push_back(v); }
        if (!row.empty()) sec->addRow(row);
    }
    model.addSection(std::move(sec));
}

void Abaqus_Reader::handleBoundary(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string type = toUpper(rec.option("TYPE", "DISPLACEMENT"));
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随 BC 保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.empty()) continue;
        const std::string& target = f[0];
        const std::string first = toUpper(f.size() > 1 ? f[1] : "");
        // ENCASTRE / PINNED / FIXED 等全约束缩写
        if (first == "ENCASTRE" || first == "FIXED") {
            auto bc = std::make_unique<DisplacementBC>(target, 1, 3, 0.0);
            bc->setAmplitudeName(ampName);
            model.addBoundaryCondition(std::move(bc));
            continue;
        }
        if (first == "PINNED") {
            auto bc = std::make_unique<DisplacementBC>(target, 1, 2, 0.0);
            bc->setAmplitudeName(ampName);
            model.addBoundaryCondition(std::move(bc));
            continue;
        }
        if (f.size() < 3) continue;
        int d1 = 1, d2 = 1; double value = 0.0;
        parseInt(f[1], d1); parseInt(f[2], d2);
        if (f.size() > 3 && !f[3].empty()) parseDouble(f[3], value);
        if (type == "VELOCITY") {
            auto bc = std::make_unique<VelocityBC>(target, d1, d2, value);
            bc->setAmplitudeName(ampName);
            model.addBoundaryCondition(std::move(bc));
        } else {
            auto bc = std::make_unique<DisplacementBC>(target, d1, d2, value);
            bc->setAmplitudeName(ampName);
            model.addBoundaryCondition(std::move(bc));
        }
    }
}

void Abaqus_Reader::handleCload(const KeywordRecord& rec, FemModle& model, Context&) {
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随载荷保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int dof = 1; double mag = 0.0;
        parseInt(f[1], dof); parseDouble(f[2], mag);
        auto load = std::make_unique<ConcentratedLoad>(f[0], dof, mag);
        load->setAmplitudeName(ampName);
        model.addLoad(std::move(load));
    }
}

void Abaqus_Reader::handleDload(const KeywordRecord& rec, FemModle& model, Context&) {
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随载荷保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        double mag = 0.0;
        parseDouble(f[2], mag);
        auto load = std::make_unique<DistributedLoad>(f[0], f[1], mag);
        load->setAmplitudeName(ampName);
        model.addLoad(std::move(load));
    }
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
    const std::string name = rec.option("NAME", "Amplitude-" + std::to_string(model.numAmplitudes() + 1));
    const std::string def  = toUpper(rec.option("DEFINITION", "TABULAR"));

    // EQUALLY SPACED：FIXED INTERVAL 必需，BEGIN 可选（默认 0）
    double fixedInterval = 0.0, begin = 0.0;
    if (def == "EQUALLY SPACED") {
        parseDouble(rec.option("FIXED INTERVAL"), fixedInterval);
        if (fixedInterval <= 0.0) {
            std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                      << "': EQUALLY SPACED needs FIXED INTERVAL > 0 - skipped\n";
            return;
        }
        parseDouble(rec.option("BEGIN"), begin);
    }

    auto amp = createAmplitude(def, name, fixedInterval, begin);
    if (!amp) {
        std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                  << "': DEFINITION=" << def << " not supported - skipped\n";
        return;
    }

    // 公共可选参数：缩放/平移、时间域、幅值模式
    double v = 0.0;
    if (parseDouble(rec.option("SCALEX"), v)) amp->setScaleX(v);
    if (parseDouble(rec.option("SCALEY"), v)) amp->setScaleY(v);
    if (parseDouble(rec.option("SHIFTX"), v)) amp->setShiftX(v);
    if (parseDouble(rec.option("SHIFTY"), v)) amp->setShiftY(v);
    amp->setTimeMode(toUpper(rec.option("TIME")) == "TOTAL TIME"
                         ? Amplitude::TimeMode::TotalTime : Amplitude::TimeMode::StepTime);
    amp->setValueMode(toUpper(rec.option("VALUE")) == "ABSOLUTE"
                          ? Amplitude::ValueMode::Absolute : Amplitude::ValueMode::Relative);

    // 数据行解析（格式因 DEFINITION 而异）
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);

        // TABULAR：最多 4 对/行
        if (auto* tab = dynamic_cast<TabularAmplitude*>(amp.get())) {
            for (std::size_t i = 0; i + 1 < f.size(); i += 2) {
                double t = 0, a = 0;
                if (parseDouble(f[i], t) && parseDouble(f[i + 1], a)) tab->addPoint(t, a);
            }
        }
        // SMOOTH STEP：与 TABULAR 同为 (t, A) 点对
        else if (auto* sm = dynamic_cast<SmoothStepAmplitude*>(amp.get())) {
            for (std::size_t i = 0; i + 1 < f.size(); i += 2) {
                double t = 0, a = 0;
                if (parseDouble(f[i], t) && parseDouble(f[i + 1], a)) sm->addPoint(t, a);
            }
        }
        // EQUALLY SPACED：纯幅值序列，最多 8 个/行
        else if (auto* eq = dynamic_cast<EquallySpacedAmplitude*>(amp.get())) {
            for (const auto& tok : f) {
                double a = 0;
                if (parseDouble(tok, a)) eq->addValue(a);
            }
        }
        // PERIODIC：首行 N, ω0, t0, a0；其后 cos/sin 系数对（共 2N 个）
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
        // MODULATED：单行 a0, A, t0, ω0, φ0
        else if (auto* mo = dynamic_cast<ModulatedAmplitude*>(amp.get())) {
            double a0 = 0, A = 0, t0 = 0, w = 0, ph = 0;
            if (f.size() >= 5 && parseDouble(f[0], a0) && parseDouble(f[1], A)
                && parseDouble(f[2], t0) && parseDouble(f[3], w) && parseDouble(f[4], ph))
                mo->setParameters(a0, A, t0, w, ph);
        }
        // DECAY：单行 a0, A, t0, τ
        else if (auto* de = dynamic_cast<DecayAmplitude*>(amp.get())) {
            double a0 = 0, A = 0, t0 = 0, tau = 0;
            if (f.size() >= 4 && parseDouble(f[0], a0) && parseDouble(f[1], A)
                && parseDouble(f[2], t0) && parseDouble(f[3], tau))
                de->setParameters(a0, A, t0, tau);
        }
        // SOLUTION DEPENDENT：单行 初值, 下限, 上限
        else if (auto* sd = dynamic_cast<SolutionDependentAmplitude*>(amp.get())) {
            double init = 1.0, mn = 0.1, mx = 1000.0;
            if (f.size() >= 1) parseDouble(f[0], init);
            if (f.size() >= 2) parseDouble(f[1], mn);
            if (f.size() >= 3) parseDouble(f[2], mx);
            sd->setRange(init, mn, mx);
        }
    }

    model.addAmplitude(std::move(amp));   // 所有权移交模型注册表
}

// ---------------------------------------------------------------------------
// *ASSEMBLY（关键字手册 ch01abk15）：NAME 必需，本身无数据行。
// 只记录总装名；其内的 *INSTANCE 由 handleInstance 处理。
// ---------------------------------------------------------------------------
void Abaqus_Reader::handleAssembly(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("NAME", "Assembly");
    model.assembly().setName(name);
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
// ---------------------------------------------------------------------------
void Abaqus_Reader::handleInstance(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME");
    if (name.empty()) { recordUnknown(rec); return; }
    const std::string partName = rec.option("PART");

    if (!partName.empty()) {
        Part* part = model.findPart(partName);
        if (!part) {
            std::cerr << "[Abaqus_Reader] WARNING: *INSTANCE '" << name
                      << "': part '" << partName << "' not found - ignored\n";
            return;
        }
        model.assembly().registerInstance(name, part);
        std::cout << "[Assembly] instance '" << name << "' -> part '"
                  << partName << "'\n";
    } else {
        Part& part = model.createPart(name);
        ctx.currentPart = &part;   // 实例块内的节点/单元归入该 Part
        model.assembly().registerInstance(name, &part);
        std::cout << "[Assembly] instance '" << name << "' (embedded geometry)\n";
    }
}

void Abaqus_Reader::handleEndInstance(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)rec; (void)model;
    ctx.currentPart = nullptr;
}

Step& Abaqus_Reader::ensureStep(FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) {
        model.addStep(Step("Step-1", Step::Type::Unknown));
        ctx.currentStepIndex = static_cast<int>(model.steps().size()) - 1;
    }
    return *model.steps()[static_cast<size_t>(ctx.currentStepIndex)];
}

void Abaqus_Reader::handleStep(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME", "Step-" + std::to_string(model.steps().size() + 1));
    model.addStep(Step(name, Step::Type::Unknown));
    ctx.currentStepIndex = static_cast<int>(model.steps().size()) - 1;
    Step& st = *model.steps()[static_cast<size_t>(ctx.currentStepIndex)];
    if (rec.hasOption("NLGEOM")) {
        const std::string v = toUpper(rec.option("NLGEOM"));
        st.setNlgeom(v.empty() || v == "YES");
    }
}

void Abaqus_Reader::handleStatic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    st = Step(st.name(), Step::Type::Static);
    st.setNlgeom(false);
    if (!rec.rawLines.empty()) {
        const auto f = splitComma(rec.rawLines.front());
        double t = 0; if (!f.empty()) parseDouble(f[0], t); st.setTimePeriod(t);
    }
}

void Abaqus_Reader::handleDynamic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    const bool explicitFlag = rec.hasOption("EXPLICIT");
    Step repl(st.name(), explicitFlag ? Step::Type::ExplicitDynamic : Step::Type::Unknown);
    repl.setNlgeom(st.nlgeom());
    repl.setOutputMode(st.outputMode());
    repl.setOutputFrequency(st.outputFrequency());
    if (!rec.rawLines.empty()) {
        const auto f = splitComma(rec.rawLines.front());
        double period = 0.0;
        for (auto it = f.rbegin(); it != f.rend(); ++it)
            if (parseDouble(*it, period)) break;
        repl.setTimePeriod(period);
    }
    st = std::move(repl);
}

void Abaqus_Reader::handleOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    if (rec.hasOption("HISTORY"))      st.setOutputMode("HISTORY");
    else if (rec.hasOption("FIELD"))   st.setOutputMode("FIELD");
    if (rec.hasOption("FREQUENCY")) {
        int f = 0;
        if (parseInt(rec.option("FREQUENCY"), f)) st.setOutputFrequency(f);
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
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        if (vars.size() == 1 && toUpper(vars[0]) == "PRESELECT") vars = {"S", "E"};
        for (auto& v : vars) v = toUpper(v);
        st.addElementOutputVars(vars);
    }
}

} // namespace DGFEM
