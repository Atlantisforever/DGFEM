#include "Abaqus_Reader.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Part.h"
#include "../Core/Section.h"
#include "../Materials/MaterialType/ElasticMaterial.h"
#include "../Element/Solid/2D/Q4.h"

#include <fstream>
#include <iostream>
#include <memory>

namespace DGFEM {

bool Abaqus_Reader::read(const std::string& path, FemModle& model) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "[Abaqus_Reader] cannot open file: " << path << "\n";
        return false;
    }

    // 第一遍：把文件切成 KeywordRecord 序列
    std::vector<KeywordRecord> records;
    std::string line;
    while (std::getline(in, line)) {
        const std::string t = trim(line);
        if (t.empty() || isCommentLine(t)) continue;
        if (isKeywordLine(t))
            records.push_back(parseKeywordLine(t));
        else if (!records.empty())
            records.back().rawLines.push_back(t);
        else
            std::cerr << "[Abaqus_Reader] WARNING: data line before any keyword ignored: "
                      << t << "\n";
    }

    // 第二遍：按顺序处理关键字
    Context ctx;
    for (const auto& rec : records)
        processKeyword(rec, model, ctx);

    // 截面 -> 单元 -> 材料 状态初始化 + 节点质量装配
    // （Part 与单元的归属、Part 的节点视图都在 buildTopology 里完成）
    model.finalizeElements();
    model.assembleLumpedMass();
    return true;
}

void Abaqus_Reader::processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string& k = rec.name;
    if      (k == "PART")           handlePart(rec, model, ctx);
    else if (k == "NODE")           handleNode(rec, model);
    else if (k == "ELEMENT")        handleElement(rec, model, ctx);
    else if (k == "NSET")           handleNset(rec, model);
    else if (k == "ELSET")          handleElset(rec, model);
    else if (k == "MATERIAL")       handleMaterial(rec, model, ctx);
    else if (k == "ELASTIC")        handleElastic(rec, model, ctx);
    else if (k == "DENSITY")        handleDensity(rec, model, ctx);
    else if (k == "SOLID SECTION")  handleSolidSection(rec, model);
    else if (k == "BOUNDARY")       handleBoundary(rec, model);
    else if (k == "CLOAD")          handleCload(rec, model);
    else if (k == "DLOAD")          handleDload(rec, model);
    else if (k == "STEP")           handleStep(rec, model, ctx);
    else if (k == "STATIC")         handleStatic(rec, model, ctx);
    else if (k == "DYNAMIC")        handleDynamic(rec, model, ctx);
    else if (k == "OUTPUT")         handleOutput(rec, model, ctx);
    else if (k == "NODE OUTPUT")    handleNodeOutput(rec, model, ctx);
    else if (k == "ELEMENT OUTPUT") handleElementOutput(rec, model, ctx);
    else if (k == "HEADING")       handleHeading(rec, model);
    else if (k == "END STEP" || k == "PREPRINT" ||
             k == "RESTART" || k == "NODE FILE" || k == "EL FILE") {
        // 已知但当前阶段不处理的关键字：静默跳过（END STEP 等结构性关键字）
    }
    else {
        recordUnknown(rec);
    }
}

// ---------------- Part / 节点 / 单元 ----------------
void Abaqus_Reader::handleHeading(const KeywordRecord& rec, FemModle& model) {
    // *HEADING 的第一条非空数据行即模型标题（Abaqus 惯例）
    for (const auto& line : rec.rawLines) {
        const std::string t = trim(line);
        if (!t.empty()) {
            model.setName(t);
            break;
        }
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
    // 单元归属于当前 Part；模型级 inp（无 *PART）落到默认 Part
    Part& part = ctx.currentPart ? *ctx.currentPart : model.defaultPart();
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 5) continue;
        int id = 0;
        if (!parseInt(f[0], id)) continue;
        std::vector<int> conn;
        for (size_t i = 1; i < f.size(); ++i) {
            int nid = 0;
            if (parseInt(f[i], nid)) conn.push_back(nid);
        }
        if (type.find("CPS4") != std::string::npos ||
            type.find("CPE4") != std::string::npos) {
            if (conn.size() == 4) {
                part.addElement(std::make_unique<Q4>(id, conn, type));
                if (!elsetName.empty()) model.createElementSet(elsetName).add(id);
            } else {
                std::cerr << "[Abaqus_Reader] WARNING: element " << id
                          << " has " << conn.size() << " nodes, Q4 needs 4, skipped\n";
            }
        } else {
            std::cerr << "[Abaqus_Reader] WARNING: unsupported element type " << type
                      << " (element " << id << " skipped; stage 1 only supports Q4)\n";
        }
    }
}

// ---------------- 集合 ----------------
void Abaqus_Reader::handleNset(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("NSET");
    if (name.empty()) { recordUnknown(rec); return; }
    auto& set = model.createNodeSet(name);
    const bool generate = rec.hasOption("GENERATE");
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (generate) {
            if (f.size() < 2) continue;
            int first = 0, last = 0, step = 1;
            parseInt(f[0], first); parseInt(f[1], last);
            if (f.size() > 2) parseInt(f[2], step);
            for (int id = first; id <= last; id += (step > 0 ? step : 1)) set.add(id);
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
            for (int id = first; id <= last; id += (step > 0 ? step : 1)) set.add(id);
        } else {
            for (const auto& tok : f) {
                int id = 0;
                if (parseInt(tok, id)) set.add(id);
            }
        }
    }
}

// ---------------- 材料 / 截面 ----------------
void Abaqus_Reader::handleMaterial(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    ctx.currentMaterial = rec.option("NAME");
    if (ctx.currentMaterial.empty()) { recordUnknown(rec); return; }
    // 先占位为线弹性材料；*ELASTIC 数据行随后填 E、nu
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
    if (ctx.currentMaterial.empty()) {
        std::cerr << "[Abaqus_Reader] WARNING: *DENSITY without *MATERIAL\n";
        return;
    }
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

// ---------------- 边界 / 载荷 ----------------
void Abaqus_Reader::handleBoundary(const KeywordRecord& rec, FemModle& model) {
    const std::string type = toUpper(rec.option("TYPE", "DISPLACEMENT"));
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        const std::string& target = f[0];
        int d1 = 1, d2 = 1; double value = 0.0;
        parseInt(f[1], d1); parseInt(f[2], d2);
        if (f.size() > 3 && !f[3].empty()) parseDouble(f[3], value);
        if (type == "VELOCITY")
            model.addBoundaryCondition(std::make_unique<VelocityBC>(target, d1, d2, value));
        else
            model.addBoundaryCondition(std::make_unique<DisplacementBC>(target, d1, d2, value));
    }
}

void Abaqus_Reader::handleCload(const KeywordRecord& rec, FemModle& model) {
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int dof = 1; double mag = 0.0;
        parseInt(f[1], dof); parseDouble(f[2], mag);
        model.addLoad(std::make_unique<ConcentratedLoad>(f[0], dof, mag));
    }
}

void Abaqus_Reader::handleDload(const KeywordRecord& rec, FemModle& model) {
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        double mag = 0.0;
        parseDouble(f[2], mag);
        model.addLoad(std::make_unique<DistributedLoad>(f[0], f[1], mag));
    }
}

// ---------------- 分析步 ----------------
Step& Abaqus_Reader::ensureStep(FemModle& model, Context& ctx) {
    if (!ctx.currentStep) {
        auto& st = model.addStep(Step("Step-1", Step::Type::Unknown));
        ctx.currentStep = &st;
    }
    return *ctx.currentStep;
}

void Abaqus_Reader::handleStep(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME", "Step-" + std::to_string(model.steps().size() + 1));
    auto& st = model.addStep(Step(name, Step::Type::Unknown));
    ctx.currentStep = &st;
    if (rec.hasOption("NLGEOM")) {
        const std::string v = toUpper(rec.option("NLGEOM"));
        st.setNlgeom(v.empty() || v == "YES");
    }
}

void Abaqus_Reader::handleStatic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    st = Step(st.name(), Step::Type::Static);
    ctx.currentStep = &st;
}

void Abaqus_Reader::handleDynamic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    if (rec.hasOption("EXPLICIT")) {
        Step repl(st.name(), Step::Type::ExplicitDynamic);
        repl.setNlgeom(st.nlgeom());
        repl.setOutputMode(st.outputMode());
        repl.setOutputFrequency(st.outputFrequency());
        if (!rec.rawLines.empty()) {
            // *DYNAMIC, EXPLICIT 数据行: [dt,] totalTime  —— 取最后一个数值为总时间
            const auto f = splitComma(rec.rawLines.front());
            double period = 0.0;
            for (auto it = f.rbegin(); it != f.rend(); ++it)
                if (parseDouble(*it, period)) break;
            repl.setTimePeriod(period);
        }
        st = repl;
    } else {
        std::cerr << "[Abaqus_Reader] WARNING: only *DYNAMIC, EXPLICIT is supported\n";
    }
    ctx.currentStep = &st;
}

// ---------------- 输出 ----------------
void Abaqus_Reader::handleOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    if (rec.hasOption("HISTORY"))      st.setOutputMode("HISTORY");
    else if (rec.hasOption("FIELD"))   st.setOutputMode("FIELD");
    if (rec.hasOption("FREQUENCY")) {
        int f = 0;
        if (parseInt(rec.option("FREQUENCY"), f)) st.setOutputFrequency(f);
    }
    ctx.currentStep = &st;
}

void Abaqus_Reader::handleNodeOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        for (auto& v : vars) v = toUpper(v);
        st.addNodeOutputVars(vars);
    }
    ctx.currentStep = &st;
}

void Abaqus_Reader::handleElementOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = ensureStep(model, ctx);
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        for (auto& v : vars) v = toUpper(v);
        st.addElementOutputVars(vars);
    }
    ctx.currentStep = &st;
}

} // namespace DGFEM
