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
    amplitudes_.clear();
    for (const auto& rec : records)
        processKeyword(rec, model, ctx);

    model.finalizeElements();
    model.assembleLumpedMass();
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
    else if (k == "STEP")           handleStep(rec, model, ctx);
    else if (k == "STATIC")         handleStatic(rec, model, ctx);
    else if (k == "DYNAMIC")        handleDynamic(rec, model, ctx);
    else if (k == "OUTPUT")         handleOutput(rec, model, ctx);
    else if (k == "NODE OUTPUT")    handleNodeOutput(rec, model, ctx);
    else if (k == "ELEMENT OUTPUT") handleElementOutput(rec, model, ctx);
    else if (k == "END PART")       ctx.currentPart = nullptr;
    else if (k == "END STEP" || k == "PREPRINT" || k == "RESTART" ||
             k == "NODE FILE" || k == "EL FILE" || k == "BULK VISCOSITY" ||
             k == "ASSEMBLY" || k == "END ASSEMBLY" ||
             k == "INSTANCE" || k == "END INSTANCE") {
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
    const std::string amplitude = rec.option("AMPLITUDE");  // 记录幅值关联（本阶段不强加）
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.empty()) continue;
        const std::string& target = f[0];
        const std::string first = toUpper(f.size() > 1 ? f[1] : "");
        // ENCASTRE / PINNED / FIXED 等全约束缩写
        if (first == "ENCASTRE" || first == "FIXED") {
            model.addBoundaryCondition(std::make_unique<DisplacementBC>(target, 1, 3, 0.0));
            continue;
        }
        if (first == "PINNED") {
            model.addBoundaryCondition(std::make_unique<DisplacementBC>(target, 1, 2, 0.0));
            continue;
        }
        if (f.size() < 3) continue;
        int d1 = 1, d2 = 1; double value = 0.0;
        parseInt(f[1], d1); parseInt(f[2], d2);
        if (f.size() > 3 && !f[3].empty()) parseDouble(f[3], value);
        if (type == "VELOCITY")
            model.addBoundaryCondition(std::make_unique<VelocityBC>(target, d1, d2, value));
        else
            model.addBoundaryCondition(std::make_unique<DisplacementBC>(target, d1, d2, value));
    }
    // 幅值关联（amplitude=xxx）记录以备求解阶段使用；本阶段边界值按给定值保存
}

void Abaqus_Reader::handleCload(const KeywordRecord& rec, FemModle& model, Context&) {
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int dof = 1; double mag = 0.0;
        parseInt(f[1], dof); parseDouble(f[2], mag);
        model.addLoad(std::make_unique<ConcentratedLoad>(f[0], dof, mag));
    }
}

void Abaqus_Reader::handleDload(const KeywordRecord& rec, FemModle& model, Context&) {
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        double mag = 0.0;
        parseDouble(f[2], mag);
        model.addLoad(std::make_unique<DistributedLoad>(f[0], f[1], mag));
    }
}

void Abaqus_Reader::handleAmplitude(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("NAME", "Amplitude-" + std::to_string(amplitudes_.size() + 1));
    const std::string def = toUpper(rec.option("DEFINITION", "TABULAR"));
    double smooth = 0.25, period = 0.0;
    if (rec.hasOption("SMOOTH")) parseDouble(rec.option("SMOOTH"), smooth);
    if (rec.hasOption("PERIOD")) parseDouble(rec.option("PERIOD"), period);
    auto amp = createAmplitude(def, name, 0.0, 0.0, period, smooth);
    if (!amp) { std::cerr << "[Abaqus_Reader] WARNING: unsupported amplitude definition " << def << "\n"; return; }
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (auto* tab = dynamic_cast<TabularAmplitude*>(amp.get())) {
            for (size_t i = 0; i + 1 < f.size(); i += 2) {
                double t = 0, v = 0;
                if (parseDouble(f[i], t) && parseDouble(f[i + 1], v)) tab->addPoint(t, v);
            }
        } else if (auto* sm = dynamic_cast<SmoothStepAmplitude*>(amp.get())) {
            std::vector<double> row;
            for (const auto& tok : f) { double v = 0; if (parseDouble(tok, v)) row.push_back(v); }
            if (!row.empty()) sm->addRow(row);
        } else if (auto* eq = dynamic_cast<EquallySpacedAmplitude*>(amp.get())) {
            for (const auto& tok : f) { double v = 0; if (parseDouble(tok, v)) eq->addValue(v); }
        } else if (auto* per = dynamic_cast<PeriodicAmplitude*>(amp.get())) {
            for (size_t i = 0; i + 1 < f.size(); i += 2) {
                double t = 0, v = 0;
                if (parseDouble(f[i], t) && parseDouble(f[i + 1], v)) per->addPoint(t, v);
            }
        }
    }
    amplitudes_[name] = std::move(amp);
}

Step& Abaqus_Reader::ensureStep(FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) {
        model.addStep(Step("Step-1", Step::Type::Unknown));
        ctx.currentStepIndex = static_cast<int>(model.steps().size()) - 1;
    }
    return const_cast<Step&>(model.steps()[static_cast<size_t>(ctx.currentStepIndex)]);
}

void Abaqus_Reader::handleStep(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME", "Step-" + std::to_string(model.steps().size() + 1));
    model.addStep(Step(name, Step::Type::Unknown));
    ctx.currentStepIndex = static_cast<int>(model.steps().size()) - 1;
    Step& st = const_cast<Step&>(model.steps()[static_cast<size_t>(ctx.currentStepIndex)]);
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
