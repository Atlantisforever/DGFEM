#include "Abaqus_Reader.h"
#include "../EngineModle/FEMModel/Interaction/Contact/GapHeat.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Part.h"
#include "../Core/Node.h"
#include "../Core/Instance.h"
#include "../Core/Element.h"
#include "../Core/Section.h"
#include "../Core/ButterworthFilter.h"
#include "../Core/ChebyshevFilter.h"
#include "../Core/OutputOperatorFilter.h"
#include "../Core/FixedMassScaling.h"
#include "../Core/VariableMassScaling.h"
#include "../Core/BulkViscosity.h"
#include "../EngineModle/FEMModel/Interaction/Contact/ContactObjects.h"
#include "../EngineModle/FEMModel/Interaction/Binding/BindingObjects.h"
#include "../EngineModle/FEMModel/Interaction/InteractionFactory.h"
#include "../EngineModle/FEMModel/section/SolidSection.h"
#include "../EngineModle/FEMModel/section/ShellSection.h"
#include "../EngineModle/FEMModel/section/BeamSection.h"
#include "../EngineModle/FEMModel/section/GasketSection.h"
#include "../EngineModle/FEMModel/section/SurfaceSection.h"
#include "../EngineModle/FEMModel/Interaction/Contact/Surface.h"
#include "../EngineModle/FEMModel/section/EulerianSection.h"
#include "../EngineModle/FEMModel/tool/Amplitude/Amplitudes.h"
#include "../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../EngineModle/FEMModel/Boundary/Load.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace DGFEM {

namespace {
bool parseSetId(const std::string& value, int& id);
bool parseFiniteAbaqusDouble(std::string value, double& result);

double inputValue(const std::string& text) {
    double value;
    if (!parseFiniteAbaqusDouble(text, value))
        throw std::invalid_argument("expected a finite value: " + text);
    return value;
}

int inputCount(const std::string& text) {
    int count;
    if (!parseSetId(text,count) || count <= 0)
        throw std::invalid_argument("expected a positive count: " + text);
    return count;
}

// 解析和运行时调度分离，读取阶段不改节点质量。
std::unique_ptr<VariableMassScaling> variableScale(const KeywordRecord& rec) {
    if (!rec.rawLines.empty()) throw std::invalid_argument("mass scaling takes no data lines");
    const auto mode = rec.hasOption("TYPE") ? Reader_KeyFile::toUpper(rec.option("TYPE")) : "BELOW MIN";
    for (const auto& opt : rec.options) {
        const auto& key = opt.first;
        if (opt.second.empty()) throw std::invalid_argument("missing value for "+key);
        if (key=="TYPE" || key=="ELSET" || key=="DT" || key=="NUMBER INTERVAL" || key=="FREQUENCY") continue;
        if (mode=="ROLLING" && (key=="FEED RATE" || key=="EXTRUDED LENGTH" ||
            key=="CROSS SECTION" || key=="CROSS SECTION NODES")) continue;
        throw std::invalid_argument("unsupported variable mass scaling option "+key);
    }
    const int parts = rec.hasOption("NUMBER INTERVAL") ? inputCount(rec.option("NUMBER INTERVAL")) : 0;
    const int freq = rec.hasOption("FREQUENCY") ? inputCount(rec.option("FREQUENCY")) : 0;
    if (freq && parts) throw std::invalid_argument("FREQUENCY and NUMBER INTERVAL are mutually exclusive");
    if (!freq && !parts && !rec.options.empty())
        throw std::invalid_argument("mass scaling requires FREQUENCY or NUMBER INTERVAL");
    const auto set = rec.option("ELSET");
    std::unique_ptr<VariableMassScaling> rule;
    if (rec.options.empty()) {
        rule = std::make_unique<VariableMassScaling>("","OFF",0,0,0.);
    } else if (mode=="ROLLING") {
        const bool full = rec.hasOption("CROSS SECTION NODES");
        if (full && rec.hasOption("CROSS SECTION"))
            throw std::invalid_argument("duplicate cross section node count");
        const int count = inputCount(rec.option(full ? "CROSS SECTION NODES" : "CROSS SECTION"));
        const double feed = inputValue(rec.option("FEED RATE"));
        const double len = inputValue(rec.option("EXTRUDED LENGTH"));
        if (feed<=0. || len<=0.) throw std::invalid_argument("rolling feed and length must be positive");
        rule = std::make_unique<RollingMassScaling>(set,freq,parts,feed,len,count);
    } else if (mode=="BELOW MIN") {
        const double dt = inputValue(rec.option("DT"));
        if (dt<=0.) throw std::invalid_argument("mass scaling DT must be positive");
        rule = std::make_unique<VariableMassScaling>(set,mode,freq,parts,dt);
    } else throw std::invalid_argument("unsupported variable mass scaling type "+mode);
    return rule;
}

// 末尾空列允许省略，内部空列不得改变参数位置。
std::vector<std::string> dataFields(const std::string& line) {
    auto cols = Reader_KeyFile::splitComma(line);
    while (!cols.empty() && cols.back().empty()) cols.pop_back();
    return cols;
}

template<std::size_t N>
std::array<double,N> inputRow(const KeywordRecord& rec) {
    std::array<double,N> row{};
    if (rec.rawLines.size()!=1) throw std::invalid_argument("expected one data row");
    const auto cols = dataFields(rec.rawLines.front());
    if (cols.size()!=N) throw std::invalid_argument("wrong parameter count");
    for (std::size_t i=0; i<N; ++i) row[i] = inputValue(cols[i]);
    return row;
}

void readTable(const KeywordRecord& rec, std::vector<HeatRow>& table) {
    const bool elastic = rec.name=="ELASTIC";
    const std::size_t width = elastic ? 2 : 1;
    if (rec.rawLines.empty() || !table.empty()) throw std::invalid_argument("empty or duplicate table");
    for (const auto& line : rec.rawLines) {
        const auto cols = dataFields(line);
        if (cols.size()<width || cols.size()>width+1) throw std::invalid_argument("invalid table width");
        HeatRow row{};
        row.value = inputValue(cols[0]);
        if (elastic) row.nu = inputValue(cols[1]);
        if (cols.size()>width) row.temp = inputValue(cols[width]);
        if ((rec.name!="EXPANSION" && row.value<=0.) || row.nu<=-1. || row.nu>=0.5)
            throw std::invalid_argument("invalid material property");
        if (rec.rawLines.size()>1 && (!row.temp || (!table.empty() && *row.temp<=*table.back().temp)))
            throw std::invalid_argument("expected strictly increasing temperatures");
        table.push_back(row);
    }
}

bool readHeatProp(const KeywordRecord& rec, MaterialDefinition& mat) {
    auto& h = mat.heat;
    const auto& key = rec.name;
    if (key=="CONDUCTIVITY") readTable(rec,h.cond);
    else if (key=="SPECIFIC HEAT") readTable(rec,h.cp);
    else if (key=="EXPANSION") {
        if (Reader_KeyFile::toUpper(rec.option("TYPE","ISO"))!="ISO" &&
            Reader_KeyFile::toUpper(rec.option("TYPE"))!="ISOTROPIC")
            throw std::invalid_argument("only isotropic thermal expansion is supported");
        h.zero = inputValue(rec.option("ZERO","0."));
        readTable(rec,h.alpha);
    }
    else if (key=="ELASTIC" || key=="DENSITY") {
        const bool elastic = key=="ELASTIC";
        if (elastic && Reader_KeyFile::toUpper(rec.option("TYPE","ISO"))!="ISO" &&
            Reader_KeyFile::toUpper(rec.option("TYPE"))!="ISOTROPIC") return false;
        if (rec.rawLines.size()==1 && dataFields(rec.rawLines.front()).size()<=(elastic?2u:1u))
            return false; // 常量走原有力学读取路径
        if (elastic) {
            readTable(rec,h.elastic);
            const auto& row = h.elastic.front();
            mat.elastic = std::array<double,2>{row.value,row.nu};
        } else {
            readTable(rec,h.rho);
            mat.density = h.rho.front().value;
        }
    } else if (key=="PLASTIC" && h.hardJC) {
        throw std::invalid_argument("duplicate plastic law after Johnson-Cook");
    } else if (key=="PLASTIC" && Reader_KeyFile::toUpper(rec.option("HARDENING"))=="JOHNSON COOK") {
        if (mat.plastic) throw std::invalid_argument("duplicate plastic law");
        h.hardJC = inputRow<6>(rec);
        if ((*h.hardJC)[4]<=(*h.hardJC)[5])
            throw std::invalid_argument("melting temperature must exceed transition temperature");
        mat.plastic = true;
    } else if (key=="RATE DEPENDENT" && Reader_KeyFile::toUpper(rec.option("TYPE"))=="JOHNSON COOK") {
        if (h.rateJC) throw std::invalid_argument("duplicate Johnson-Cook rate law");
        h.rateJC = inputRow<2>(rec);
        if ((*h.rateJC)[0]<0. || (*h.rateJC)[1]<=0.)
            throw std::invalid_argument("invalid Johnson-Cook rate parameters");
    } else if (key=="INELASTIC HEAT FRACTION") {
        if (h.inelasticHeatFraction)
            throw std::invalid_argument("duplicate inelastic heat fraction");
        // 仅在写出关键字但省略系数时采用 0.9。
        const bool empty = rec.rawLines.empty() ||
            (rec.rawLines.size()==1 && dataFields(rec.rawLines.front()).empty());
        const double frac = empty ? .9 : inputRow<1>(rec)[0];
        if (frac<0. || frac>1.)
            throw std::invalid_argument("inelastic heat fraction must be between zero and one");
        h.inelasticHeatFraction = frac;
    } else return false;
    mat.inputKeywords.push_back({key,rec.options,rec.rawLines});
    return true;
}

bool validateGeometryBlocks(const std::vector<KeywordRecord>& records, bool& hasAssembly) {
    enum class Block { Model, Part, Assembly, Instance };
    Block block = Block::Model;
    bool inStep = false;
    const auto invalid = [](const std::string& message) {
        std::cerr << "[Abaqus_Reader] ERROR: " << message << '\n';
        return false;
    };
    // 先校验几何块边界，避免错误作用域污染随后读取的节点和集合。
    for (const auto& record : records) {
        const auto& key = record.name;
        if (key == "PART" || key == "ASSEMBLY") {
            if (block != Block::Model || inStep)
                return invalid("*" + key + " must appear outside geometry blocks and analysis steps");
            if (key == "PART") {
                block = Block::Part;
            } else {
                if (hasAssembly) return invalid("multiple *ASSEMBLY blocks");
                hasAssembly = true;
                block = Block::Assembly;
            }
        } else if (key == "INSTANCE") {
            if (block != Block::Assembly) return invalid("*INSTANCE must appear directly inside *ASSEMBLY");
            block = Block::Instance;
        } else if (key == "END INSTANCE") {
            if (block != Block::Instance) return invalid("unmatched *END INSTANCE");
            block = Block::Assembly;
        } else if (key == "END PART" || key == "END ASSEMBLY") {
            const auto expected = key == "END PART" ? Block::Part : Block::Assembly;
            if (block == Block::Instance && expected == Block::Assembly)
                return invalid("missing *END INSTANCE before *END ASSEMBLY");
            if (block != expected) return invalid("unmatched *" + key);
            block = Block::Model;
        } else if (key == "STEP" || key == "END STEP") {
            if (block != Block::Model) return invalid("unclosed geometry block before *" + key);
            inStep = key == "STEP";
        }
    }
    return block == Block::Model || invalid("unclosed geometry block at end of file");
}
}

Abaqus_Reader::~Abaqus_Reader() = default;

bool Abaqus_Reader::read(const std::string& path, FemModle& model) {
    std::cout << "[DGFEM] Reader=Abaqus_Reader input=" << path << '\n';
    std::ifstream in(path);
    if (!in) {
        std::cerr << "[Abaqus_Reader] cannot open file: " << path << "\n";
        return false;
    }

    //第一遍：切分为 KeywordRecord 序列
    std::vector<KeywordRecord> records;
    std::string line;
    std::size_t lineNumber = 0;
    // 记录首条关键字前是否出现数据及其行号。
    bool earlyData = false;
    std::size_t badLine = 0;
    while (std::getline(in, line)) {
        ++lineNumber;
        // 去掉行尾 \r 与首尾空白
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::string t = trim(line);
        if (t.empty() || isCommentLine(t)) continue;
        if (isKeywordLine(t)) {
            // Abaqus 关键字行以逗号结束时，下一行仍属参数，不能当作数据行。
            std::string header = t;
            while (header.back() == ',') {
                if (!std::getline(in, line)) {
                    std::cerr << "Incomplete keyword continuation at line " << lineNumber << '\n';
                    return false;
                }
                ++lineNumber;
                const auto next = trim(line);
                if (next.empty() || isCommentLine(next)) continue;
                if (isKeywordLine(next)) {
                    std::cerr << "Missing keyword continuation before line " << lineNumber << '\n';
                    return false;
                }
                header += next;
            }
            KeywordRecord rec = parseKeywordLine(header);
            // 给定加速度需要独立的时间积分，遇到此输入时中止模型读取。
            if (rec.name == "BOUNDARY" && toUpper(rec.option("TYPE")) == "ACCELERATION") {
                std::cerr << "[Abaqus_Reader] ERROR: *BOUNDARY, TYPE=ACCELERATION is not supported"
                          << " at line " << lineNumber << " in '" << path << "'\n";
                return false;
            }
            records.push_back(std::move(rec));
        } else if (!records.empty()) {
            records.back().rawLines.push_back(t);
        } else {
            std::cerr << "[Abaqus_Reader] WARNING: data line before any keyword ignored: " << t << "\n";
            earlyData = true;
            if (badLine == 0) badLine = lineNumber;
        }
    }

    if (records.empty()) {
        std::cerr << "[Abaqus_Reader] ERROR: no Abaqus keyword records found in '"
                  << path << "'\n";
        return false;
    }
    if (earlyData) {
        // Some Abaqus-exported decks contain a plain-text preamble before
        // their first keyword. Keep the diagnostic, but allow the structured
        // keyword portion to be read as a model fragment.
        std::cerr << "[Abaqus_Reader] WARNING: data appeared before the first keyword at line "
                  << badLine << " in '" << path << "', preamble ignored\n";
    }

    // 第二遍：按 Abaqus 出现顺序处理
    Context ctx;
    // 材料表通常位于分析步之前。
    for (const auto& item : records)
        if (item.name=="DYNAMIC TEMPERATURE-DISPLACEMENT") ctx.coupled = true;
    // 控制块可在截面之后定义。热力显式默认一阶，原有纯力学设置不变。
    if (ctx.coupled) {
        for (const auto& item : records) {
            if (item.name!="SECTION CONTROLS") continue;
            const auto order = toUpper(item.option("SECOND ORDER ACCURACY","NO"));
            if (order!="YES" && order!="NO") {
                std::cerr << "invalid SECOND ORDER ACCURACY\n";
                return false;
            }
            if (order=="YES") ctx.orderTwo.insert(labelKey(item.option("NAME")));
        }
    }
    if (!validateGeometryBlocks(records, ctx.hasAssembly)) return false;
    for (const auto& rec : records) {
        // 一个异常关键字不能中断整个文件的模型构造。保留关键字上下文，
        // 输出可定位的错误并继续读取后续块，保证批量算例不会因单个
        // 未完善关键字直接崩溃。
        try {
            processKeyword(rec, model, ctx);
        } catch (const std::exception& ex) {
            std::cerr << "[Abaqus_Reader] ERROR: keyword *" << rec.name
                      << " failed: " << ex.what() << "\n";
            if (ctx.coupled || rec.name == "DGFEM ADAPTIVITY" || rec.name == "DGFEM WELD SOURCE") return false;
            recordUnknown(rec);
        } catch (...) {
            std::cerr << "[Abaqus_Reader] ERROR: keyword *" << rec.name
                      << " failed with unknown exception\n";
            recordUnknown(rec);
        }
    }

    // *MATERIAL has no explicit end keyword; finalize its accumulated definition at EOF.
    finalizeCurrentMaterial(model, ctx);

    const auto addRefs = [&](const NodeIdMap& ids, const std::string& scope) {
        for (const auto& [inputId, modelId] : ids)
            model.recordInputNodeReference(modelId, inputId, scope);
    };
    addRefs(ctx.modelNodeIds, {});
    addRefs(ctx.assemblyNodeIds, model.assembly().name());
    // 源定义 Part 的节点保持局部号，不进入 partNodeIdMap，因此这里只遍历计算网格。
    for (const auto& [part, ids] : ctx.partNodeIdMap)
        addRefs(ids, part->instance() ? part->instance()->name() : part->name());

    // 幅值引用校验：*BOUNDARY/*CLOAD/*DLOAD 的 AMPLITUDE= 引用必须已有定义。
    // 目标对象可能在模型级（*STEP 之前）或分析步内，两处都要检查。
    auto checkAmp = [&model](const std::string& an, const std::string& what,
                                   const std::string& target) {
        if (!an.empty() && !model.findAmplitude(an))
            std::cerr << "[Abaqus_Reader] WARNING: amplitude '" << an
                      << "' referenced by " << what << " on '" << target
                      << "' is not defined\n";
    };
    for (const auto& bc : model.boundaryConditions())
        checkAmp(bc->amplitudeName(), "*BOUNDARY", bc->target());
    for (const auto& ld : model.loads())
        checkAmp(ld->amplitudeName(), ld->kind(), ld->target());
    for (const Step* st : model.steps()) {
        for (const auto& bc : st->boundaryConditions())
            checkAmp(bc->amplitudeName(), "*BOUNDARY(step)", bc->target());
        for (const auto& ld : st->loads())
            checkAmp(ld->amplitudeName(), ld->kind() + "(step)", ld->target());
    }
    return true;
}

bool Abaqus_Reader::readHeat(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const auto& k = rec.name;
    if (k=="DGFEM WELD SOURCE") {
        if (ctx.currentStepIndex<0 || ctx.awaitingAnalysis || !rec.options.empty() || rec.rawLines.size()!=1)
            throw std::invalid_argument("DGFEM WELD SOURCE requires one row in a coupled explicit step");
        auto& heat = getOrCreateCurrentStep(model,ctx).heat();
        const auto cols = dataFields(rec.rawLines.front());
        if (!heat.explicitTD || heat.weldSource || cols.size()!=8)
            throw std::invalid_argument("expected one weld source per step: power,sigma,x0,y0,z0,x1,y1,z1");
        WeldSource src{inputValue(cols[0]),inputValue(cols[1]),{},{}};
        if (!(src.power>0. && src.sigma>0.))
            throw std::invalid_argument("weld power and sigma must be positive");
        for (int j=0; j<3; ++j) {
            src.start[j] = inputValue(cols[j+2]);
            src.end[j] = inputValue(cols[j+5]);
        }
        heat.weldSource = src;
        return true;
    }
    if (k=="PHYSICAL CONSTANTS" && rec.hasOption("ABSOLUTE ZERO")) {
        model.absZero_ = inputValue(rec.option("ABSOLUTE ZERO"));
        return true;
    }
    if (ctx.currentMaterial && readHeatProp(rec,*ctx.currentMaterial)) return true;
    if (k=="DYNAMIC TEMPERATURE-DISPLACEMENT") {
        if (!ctx.awaitingAnalysis || ctx.currentStepIndex<0 || !rec.hasOption("EXPLICIT"))
            throw std::invalid_argument("expected an explicit procedure after *STEP");
        Step& step = getOrCreateCurrentStep(model,ctx);
        if (rec.rawLines.size()!=1) throw std::invalid_argument("expected one time control row");
        const auto cols = dataFields(rec.rawLines.front());
        if (cols.size()<2) throw std::invalid_argument("missing step period");
        const double period = inputValue(cols[1]);
        if (period<=0.) throw std::invalid_argument("invalid step period");
        step.setType(Step::Type::CoupledTemperatureDisplacement);
        step.setAnalysisKeyword(k);
        step.setDefaultNlgeom(true);
        step.setTimePeriod(period);
        step.heat().explicitTD = true;
        const bool direct = rec.hasOption("DIRECT USER CONTROL");
        if (rec.options.size() != 1u + direct + rec.hasOption("ELEMENT BY ELEMENT") ||
            (direct && rec.hasOption("ELEMENT BY ELEMENT")))
            throw std::invalid_argument("unsupported coupled increment control");
        if (direct) {
            if (cols.size()!=2) throw std::invalid_argument("expected fixed increment and period");
            step.heat().fixedDt = inputValue(cols[0]);
            if (step.heat().fixedDt<=0.) throw std::invalid_argument("invalid fixed time increment");
        } else {
            if (!cols[0].empty() || cols.size()>4 || (cols.size()>2 && !cols[2].empty()))
                throw std::invalid_argument("expected , period, , maximum increment");
            if (cols.size()==4) {
                const double cap = inputValue(cols[3]);
                if (cap<=0.) throw std::invalid_argument("invalid maximum time increment");
                step.setMaxTimeIncrement(cap);
            }
        }
        ctx.awaitingAnalysis = false;
        return true;
    }
    if (k=="INITIAL CONDITIONS" && toUpper(rec.option("TYPE"))=="VELOCITY") {
        if (rec.rawLines.empty() || ctx.currentStepIndex>=0 || rec.options.size()!=1)
            throw std::invalid_argument("expected model-level nodal initial velocities");
        for (const auto& line : rec.rawLines) {
            const auto cols = dataFields(line);
            if (cols.size()!=3 || cols[0].empty() || inputCount(cols[1])>Node::kNDof)
                throw std::invalid_argument("expected node or set, mechanical DOF, velocity");
            inputValue(cols[2]);
        }
        model.addDataBlock(std::make_unique<ControlBlock>(k,rec.rawLines,rec.options,-1));
        return true;
    }
    if (k=="INITIAL CONDITIONS" && toUpper(rec.option("TYPE"))=="TEMPERATURE") {
        if (rec.rawLines.empty()) throw std::invalid_argument("missing temperature data");
        for (const auto& line : rec.rawLines) {
            const auto cols = dataFields(line);
            if (cols.size()!=2 || cols[0].empty()) throw std::invalid_argument("expected target, temperature");
            model.initTemp_.emplace_back(cols[0],inputValue(cols[1]));
        }
        return true;
    }
    if (k=="DGFEM THERMOELASTIC") {
        if (ctx.currentStepIndex<0 || !rec.rawLines.empty() || rec.options.size()!=1 ||
            toUpper(rec.option("REVERSIBLE"))!="YES")
            throw std::invalid_argument("expected step option *DGFEM THERMOELASTIC, REVERSIBLE=YES");
        getOrCreateCurrentStep(model,ctx).heat().reversible = true;
        return true;
    }
    if (k=="DFLUX") {
        const auto op = rec.hasOption("OP") ? toUpper(rec.option("OP")) : "MOD";
        if (ctx.currentStepIndex<0 || rec.options.size() != (rec.hasOption("OP") ? 1u : 0u) ||
            (op!="MOD" && op!="NEW") || (rec.rawLines.empty() && op!="NEW"))
            throw std::invalid_argument("expected step *DFLUX with OP=MOD or NEW");
        auto& heat = getOrCreateCurrentStep(model,ctx).heat();
        if (heat.fluxNew && *heat.fluxNew != (op=="NEW"))
            throw std::invalid_argument("inconsistent DFLUX OP in one step");
        heat.fluxNew = op=="NEW";
        for (const auto& line : rec.rawLines) {
            const auto cols = dataFields(line);
            if (cols.size()!=3 || cols[0].empty()) throw std::invalid_argument("invalid DFLUX row");
            const auto face = toUpper(cols[1]);
            if (face!="BF" && (face.size()!=2 || face[0]!='S' || face[1]<'1' || face[1]>'6'))
                throw std::invalid_argument("expected BF or S1..S6");
            heat.sources.push_back({cols[0],face,inputValue(cols[2])});
        }
        return true;
    }
    if (k=="SFILM" || k=="VARIABLE MASS SCALING") {
        if (ctx.currentStepIndex<0) throw std::invalid_argument("missing step");
        auto& heat = getOrCreateCurrentStep(model,ctx).heat();
        if (k=="SFILM") {
            const auto op = rec.hasOption("OP") ? toUpper(rec.option("OP")) : "MOD";
            const auto mode = rec.hasOption("TRANSITION") ? toUpper(rec.option("TRANSITION")) : "TOUCHING";
            for (const auto& opt : rec.options) {
                const auto& key = opt.first;
                if (key!="OP" && key!="TRANSITION" && key!="SINK AMPLITUDE" && key!="FILM AMPLITUDE")
                    throw std::invalid_argument("unsupported SFILM option "+key);
                if (opt.second.empty()) throw std::invalid_argument("missing SFILM option value");
            }
            if ((op!="NEW" && op!="MOD") || (rec.rawLines.empty() && op!="NEW") ||
                (heat.filmNew && *heat.filmNew!=(op=="NEW")))
                throw std::invalid_argument("expected consistent SFILM OP=MOD or NEW and film data");
            if (mode!="TOUCHING" && mode!="NONE")
                throw std::invalid_argument("expected SFILM TRANSITION=TOUCHING or NONE");
            heat.filmNew = op=="NEW";
            for (const auto& line : rec.rawLines) {
                const auto cols = dataFields(line);
                if (cols.size()!=4 || cols[0].empty() || toUpper(cols[1])!="F")
                    throw std::invalid_argument("expected surface, F, sink temperature, coefficient");
                const double h = inputValue(cols[3]);
                if (h<0.) throw std::invalid_argument("negative SFILM coefficient");
                heat.films.push_back({cols[0],inputValue(cols[2]),h,rec.option("SINK AMPLITUDE"),
                                      rec.option("FILM AMPLITUDE"),mode=="TOUCHING"});
            }
        } else {
            auto& step = getOrCreateCurrentStep(model,ctx);
            if (!step.heat().explicitTD) throw std::invalid_argument("expected an explicit thermal step");
            model.addMassScaling(variableScale(rec));
            step.addMassScaling(model.massScalings().back().get());
        }
        model.addDataBlock(std::make_unique<ControlBlock>(k,rec.rawLines,rec.options,ctx.currentStepIndex));
        return true;
    }
    if (k=="SECTION CONTROLS" || k=="RESTART") {
        if (k=="SECTION CONTROLS" && rec.option("NAME").empty())
            throw std::invalid_argument("missing section controls name");
        model.addDataBlock(std::make_unique<ControlBlock>(k,rec.rawLines,rec.options,ctx.currentStepIndex));
        return true;
    }
    if (k=="GAP HEAT GENERATION") {
        if (ctx.gapSet) throw std::invalid_argument("duplicate GAP HEAT GENERATION");
        if (!ctx.inProp || ctx.currentStepIndex>=0 || !rec.options.empty() || rec.rawLines.size()>1)
            throw std::invalid_argument("expected GAP HEAT GENERATION under SURFACE INTERACTION");
        ctx.gapSet = true;
        std::array<double,2> row{1.,.5};
        if (!rec.rawLines.empty()) {
            const auto cols = dataFields(rec.rawLines.front());
            if (cols.size()>2) throw std::invalid_argument("expected heat fraction, secondary share");
            for (std::size_t i=0; i<cols.size(); ++i)
                if (!cols[i].empty()) row[i] = inputValue(cols[i]);
        }
        if (row[0]<0. || row[1]<0. || row[1]>1.) throw std::invalid_argument("invalid heat partition");
        auto gap = std::make_unique<GapHeat>(ctx.currentStepIndex,rec.rawLines,row[0],row[1]);
        gap->setOptions(rec.options);
        model.addInteraction(std::move(gap));
        return true;
    }
    return false;
}

void Abaqus_Reader::processKeyword(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string& k = rec.name;
    if (k=="SURFACE INTERACTION") {
        ctx.inProp = !rec.option("NAME").empty();
        ctx.gapSet = false;
    } else if (k!="FRICTION" && k!="SURFACE BEHAVIOR" && k!="CONTACT DAMPING" &&
               k!="GAP HEAT GENERATION") {
        ctx.inProp = ctx.gapSet = false;
    }
    if (k == "DGFEM ADAPTIVITY") {
        handleAdapt(rec, model, ctx);
        return;
    }
    if (ctx.discardInstance) {
        // 无效实例的节点、单元和集合不能落进 Assembly 作用域。
        if (k == "END INSTANCE") ctx.discardInstance = false;
        return;
    }
    if (rec.name=="DGFEM WELD SOURCE" && !ctx.coupled)
        throw std::invalid_argument("DGFEM WELD SOURCE requires a coupled explicit analysis");
    if (ctx.coupled && readHeat(rec,model,ctx)) return;
    if (ctx.awaitingAnalysis && ctx.currentStepIndex >= 0 &&
        k != "END STEP" && k != "NSET" && k != "ELSET") {
        if (k == "BUCKLE") {
            Step& st = getOrCreateCurrentStep(model, ctx);
            st.setType(Step::Type::Buckle);
            st.setAnalysisKeyword(k);
            ctx.awaitingAnalysis = false;
            return;
        }
        const std::map<std::string, Step::Type> stepTypes = {
            {"COUPLED THERMAL-ELECTRICAL", Step::Type::CoupledThermalElectrical},
            {"COUPLED TEMPERATURE-DISPLACEMENT", Step::Type::CoupledTemperatureDisplacement},
            {"FREQUENCY", Step::Type::Frequency}, {"HEAT TRANSFER", Step::Type::HeatTransfer},
            {"GEOSTATIC", Step::Type::Geostatic}, {"MAGNETOSTATIC", Step::Type::Magnetostatic},
            {"ELECTROMAGNETIC", Step::Type::Electromagnetic}, {"SOILS", Step::Type::Soils},
            {"VISCO", Step::Type::Visco}, {"STEADY STATE DYNAMIC", Step::Type::SteadyStateDynamics},
            {"STEADY STATE DYNAMICS", Step::Type::SteadyStateDynamics}
        };
        const auto typeIt = stepTypes.find(k);
        if (typeIt != stepTypes.end()) {
            Step& st = getOrCreateCurrentStep(model, ctx);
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
    // 每条 KeywordRecord 在这里按关键字分派；各 handler 由对应的 INP 关键字触发。
    if      (k == "HEADING")        handleHeading(rec, model);
    else if (k == "PART")           handlePart(rec, model, ctx);
    else if (k == "NODE")           handleNode(rec, model, ctx);
    else if (k == "NGEN")           handleNgen(rec, model, ctx);
    else if (k == "NODAL THICKNESS") handleNodalThickness(rec, model, ctx);
    else if (k == "ELEMENT")        handleElement(rec, model, ctx);
    else if (k == "ELGEN")          handleElgen(rec, model, ctx);
    else if (k == "NSET")           handleNset(rec, model, ctx);
    else if (k == "ELSET")          handleElset(rec, model, ctx);
    else if (k == "MATERIAL")       handleMaterial(rec, model, ctx);
    else if (k == "ELASTIC")        handleElastic(rec, model, ctx);
    else if (k == "HYPERELASTIC")  handleHyperelastic(rec, model, ctx);
    else if (k == "SUPERELASTIC") handleSuperelastic(rec, model, ctx);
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
    else if (k == "ORIENTATION")   handleOrientation(rec, model);
    else if (k == "BOUNDARY")       handleBoundary(rec, model, ctx);
    else if (k == "CLOAD")          handleCload(rec, model, ctx);
    else if (k == "DLOAD" || k == "DSLOAD") handleDload(rec, model, ctx);
    else if (k == "AMPLITUDE")      handleAmplitude(rec, model);
    else if (k == "ASSEMBLY")       handleAssembly(rec, model, ctx);
    else if (k == "END ASSEMBLY")   handleEndAssembly(rec, model, ctx);
    else if (k == "INSTANCE")       handleInstance(rec, model, ctx);
    else if (k == "END INSTANCE")   handleEndInstance(rec, model, ctx);
    else if (k == "STEP")           handleStep(rec, model, ctx);
    else if (k == "STATIC")         handleStatic(rec, model, ctx);
    else if (k == "DYNAMIC")        handleDynamic(rec, model, ctx);
    else if (k == "OUTPUT")         handleOutput(rec, model, ctx);
    else if (k == "NODE OUTPUT")    handleNodeOutput(rec, model, ctx);
    else if (k == "ELEMENT OUTPUT") handleElementOutput(rec, model, ctx);
    else if (k == "ENERGY OUTPUT")  handleEnergyOutput(rec, model, ctx);
    else if (k == "END PART")       ctx.currentPart = nullptr;
    else if (k == "END STEP") {
        // Close the current Abaqus step so following model-level keywords
        // cannot accidentally inherit its boundary/load ownership.
        ctx.currentStepIndex = -1;
        ctx.currentOutputRequestIndex = -1;
        ctx.awaitingAnalysis = false;
    }
    else if (k == "PREPRINT" || k == "RESTART" ||
             k == "NODE FILE" || k == "EL FILE" || k == "NODE PRINT" ||
             k == "EL PRINT" || k == "ENERGY PRINT" || k == "FREQUENCY" ||
             k == "MODAL" || k == "STEADY STATE" || k == "STEADY" ||
             k == "DISTRIBUTION" || k == "BEAM GENERAL SECTION" ||
             k == "TRANSFORM" || k == "RIGID" ||
             k == "INITIAL CONDITIONS" ||
             k == "STEADY STATE DYNAMICS" || k == "BUCKLE" ||
             k == "COUPLED TEMPERATURE-DISPLACEMENT" || k == "BASE MOTION" ||
             k == "SPRING" || k == "CONNECTOR" || k == "MASS" ||
             k == "INERTIA" || k == "ROTARY INERTIA" || k == "INITIAL" ||
             k == "TEMPERATURE" || k == "EXPANSION" || k == "BASE" ||
             k == "PARAMETER" || k == "NFILL" || k == "NCOPY" ||
             k == "VISCOELASTIC" || k == "CREEP" ||
             k == "CONDUCTIVITY" || k == "SPECIFIC HEAT" || k == "DAMAGE" ||
             k == "USER" || k == "COUPLED" || k == "ENERGY") {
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
    ctx.currentPart = &model.createPart(name, ctx.hasAssembly);
}

// ---- 节点编号命名空间 ------------------------------------------------
Abaqus_Reader::NodeIdMap& Abaqus_Reader::nodeIdMap(Context& ctx, const Instance* instance) {
    if (!instance) instance = ctx.currentInstance;
    Part* part = instance ? instance->part() : ctx.currentPart;
    if (part) return ctx.partNodeIdMap[part];
    return ctx.inAssembly ? ctx.assemblyNodeIds : ctx.modelNodeIds;
}

int Abaqus_Reader::globalNodeIdFor(FemModle& model, Context& ctx, int localId,
                                  const Instance* instance) {
    // 调用时机：计算网格节点/连接需要模型编号时；源定义 Part 的节点不调用此函数。
    auto& ids = nodeIdMap(ctx, instance);
    const auto it = ids.find(localId);
    if (it != ids.end()) return it->second;
    // 定义 Part 的节点走 Part::addDefinitionNode()，不会进入这张全局表。
    const int globalId = model.allocateNodeId();
    ids.emplace(localId, globalId);
    const Instance* owner = instance ? instance : ctx.currentInstance;
    Set::MeshScope scope = Set::MeshScope::Model;
    if (owner || ctx.currentPart) {
        scope = Set::MeshScope::Owner;
    } else if (ctx.inAssembly) {
        scope = Set::MeshScope::Assembly;
    }
    ctx.nodeReferences.emplace(globalId, Set::Member{localId, owner, scope});
    return globalId;
}

// 触发时机：*NODE 的有效数据行，或 *NGEN 生成的每个中间节点。
// 源定义 Part 保存局部模板节点；其他作用域创建计算节点并使用模型全局编号。
void Abaqus_Reader::createInputNode(FemModle& model, Context& ctx, int id, double x, double y, double z) {
    // 触发条件：从 *NODE 数据行或 *NGEN 生成节点进入本函数，且当前处于源 *PART 块。
    // 源定义 Part 只保存模板网格：节点号保持 INP 局部号，不参与全局编号。
    // 装配阶段由 copyInstanceMesh() 为实例副本重新分配全局号。
    if (ctx.currentPart && ctx.currentPart->isDefinition()) {
        ctx.currentPart->addDefinitionNode(id, x, y, z);
        return;
    }
    // 触发条件：当前节点不属于源定义 Part（例如普通 Part、实例内嵌几何、
    // Assembly 直属几何或模型级节点）；从 *NODE 数据行或 *NGEN 插值节点到达此处。
    const int nodeId = globalNodeIdFor(model, ctx, id);
    // 实例、普通 Part、Assembly 直属几何统一由 elementPart() 解析归属；
    // 三者都不在时才是模型级节点（没有归属 Part）。
    Part* part = ctx.currentInstance || ctx.currentPart || ctx.inAssembly ? &elementPart(model, ctx) : nullptr;
    model.addNode(nodeId, x, y, z, id, part);
}

// 触发时机：处理节点/单元等需要确定几何归属的关键字时，由对应 handler 调用。
Part& Abaqus_Reader::elementPart(FemModle& model, const Context& ctx) {
    if (ctx.currentPart) return *ctx.currentPart;
    if (ctx.currentInstance) return *ctx.currentInstance->part();
    if (!ctx.inAssembly) return model.defaultPart();
    auto& assembly = model.assembly();
    if (!assembly.geometryPart()) {
        std::string name = "ASSEMBLY-GEOMETRY";
        while (model.findPart(name)) name += '_';
        assembly.setGeometryPart(&model.createPart(name));
    }
    return *assembly.geometryPart();
}

// 触发时机：*INSTANCE 指定 PART= 且源定义 Part 找到后，由 handleInstance() 调用。
// 此处将源 Part 的局部模板复制为实例计算网格，并为副本分配全局节点号。
Instance& Abaqus_Reader::copyInstanceMesh(FemModle& model, Context& ctx, const Part& source,
    const std::string& name) {
    auto& instance = model.createInstance(name, source.name());
    auto& InstaPart = *instance.part();
    InstaPart.inheritSectionsFrom(source);
    InstaPart.inheritSetsFrom(source);
    for (const Node* node : source.declaredNodes()) {
        const int cloneId = globalNodeIdFor(model, ctx, node->externalId(), &instance);
        const auto& input = node->inputCoordinates();
        Node* instNode =
            model.addNode(cloneId, input[0], input[1], input[2], node->externalId(), &InstaPart);
        if (const auto thickness = node->nodalThickness())
            instNode->setNodalThickness(*thickness);
    }
    for (const Element* element : source.elements()) {
        std::vector<int> conn;
        conn.reserve(element->nodeIds().size());
        // 源 Part 的连接使用 INP 标签。缺失节点仍保留可诊断的实例引用。
        for (int id : element->nodeIds())
            conn.push_back(globalNodeIdFor(model, ctx, id, &instance));
        auto InsEle = createElementByType(element->type(), element->getId(), conn);
        InsEle->setConnectorGroundAtFirstEnd(element->connectorGroundAtFirstEnd());
        InsEle->setHourglassControl(element->hourglassControl());
        InstaPart.addElement(std::move(InsEle));
    }
    return instance;
}

// 触发时机：processKeyword() 遇到 *NODE；每条有效数据行调用 createInputNode()。
void Abaqus_Reader::handleNode(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string nsetName = rec.option("NSET");
    NodeSet* set = nsetName.empty() ? nullptr : &createNodeSet(model, ctx, nsetName);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        int id = 0; double x = 0, y = 0, z = 0;
        if (!parseInt(f[0], id) || !parseDouble(f[1], x) || !parseDouble(f[2], y)) continue;
        if (f.size() > 3) parseDouble(f[3], z);
        // 当前关键字块的每个有效节点数据行都进入统一创建入口；
        // 是否需要转成全局号由 createInputNode() 根据 Part 角色决定。
        createInputNode(model, ctx, id, x, y, z);
        if (set) addSetId(ctx, *set, id, nullptr);
    }
}

// 触发时机：processKeyword() 遇到 *NGEN；端点有效时，对每个中间节点调用 createInputNode()。
void Abaqus_Reader::handleNgen(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    // Generate linearly interpolated nodes from the Abaqus endpoint syntax
    // first, last, increment. This covers the common generated-node examples
    // while preserving the same model-level node ownership as *NODE.
    if (rec.hasOption("LINE")) { recordUnknown(rec); return; }
    const std::string nsetName = rec.option("NSET");
    NodeSet* set = nsetName.empty() ? nullptr : &createNodeSet(model, ctx, nsetName);
    // 定义 Part 在自己的局部网格里查端点；其他作用域用全局号映射。
    const bool definition = ctx.currentPart && ctx.currentPart->isDefinition();
    const NodeIdMap* ids = definition ? nullptr : &nodeIdMap(ctx);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 2) continue;
        int first = 0, last = 0, increment = 1;
        if (!parseInt(f[0], first) || !parseInt(f[1], last)) continue;
        if (f.size() > 2) parseInt(f[2], increment);
        if (increment == 0) continue;
        const Node* a = nullptr;
        const Node* b = nullptr;
        if (definition) {
            a = ctx.currentPart->findDeclaredNodeByInputId(first);
            b = ctx.currentPart->findDeclaredNodeByInputId(last);
        } else {
            const auto firstId = ids->find(first);
            const auto lastId = ids->find(last);
            if (firstId == ids->end() || lastId == ids->end()) continue;
            a = model.findNode(firstId->second);
            b = model.findNode(lastId->second);
        }
        if (!a || !b) continue;
        const int count = (last - first) / increment;
        if (count <= 0) continue;
        if (set) addSetId(ctx, *set, first, nullptr);
        for (int i = 1; i < count; ++i) {
            const int id = first + i * increment;
            const double t = static_cast<double>(i) / static_cast<double>(count);
            createInputNode(model, ctx, id,
                            a->x() + t * (b->x() - a->x()),
                            a->y() + t * (b->y() - a->y()),
                            a->z() + t * (b->z() - a->z()));
            if (set) addSetId(ctx, *set, id, nullptr);
        }
        if (set) addSetId(ctx, *set, last, nullptr);
    }
}

// *NODAL THICKNESS is valid in a Part or Part-instance mesh scope.
// Values are stored on the corresponding Node; *SHELL SECTION controls their use.
void Abaqus_Reader::handleNodalThickness(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (rec.hasOption("INPUT")) {
        std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS, INPUT= is not supported yet\n";
        recordUnknown(rec);
        return;
    }
    if (ctx.discardInstance) return;

    const Instance* instance = ctx.currentInstance;
    Part* part = instance ? instance->part() : ctx.currentPart;
    if (!part) {
        std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS must be defined in a Part or Part instance\n";
        recordUnknown(rec);
        return;
    }

    const auto findNodes = [&](const std::string& target, std::vector<Node*>& nodes) {
        int inputId = 0;
        if (parseSetId(target, inputId)) {
            if (Node* node = part->findDeclaredNodeByInputId(inputId)) {
                nodes.push_back(node);
                return true;
            }
            std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS in Part '"
                      << part->name() << "' references missing INP node " << inputId << '\n';
            return false;
        }

        const Set* set = findSetReference(model, ctx, target, true, instance);
        if (!set || !set->unresolvedReferences().empty()) {
            std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS in Part '"
                      << part->name() << "' references unresolved NSET '" << target << "'"
                      << '\n';
            return false;
        }
        for (const auto& member : set->members()) {
            if (member.meshScope != Set::MeshScope::Owner ||
                (member.instance && member.instance != instance)) {
                std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS NSET '"
                          << target << "' contains a node outside the current Part/instance mesh\n";
                return false;
            }
            Node* node = part->findDeclaredNodeByInputId(member.id);
            if (!node) {
                std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS NSET '"
                          << target << "' references missing INP node " << member.id << '\n';
                return false;
            }
            nodes.push_back(node);
        }
        if (nodes.empty()) {
            std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS NSET '"
                      << target << "' is empty\n";
            return false;
        }
        return true;
    };

    const bool generate = rec.hasOption("GENERATE");
    for (const auto& line : rec.rawLines) {
        const auto fields = splitComma(line);
        if (!generate) {
            const bool extraData = fields.size() > 2 &&
                std::any_of(fields.begin() + 2, fields.end(), [](const std::string& field) {
                    return !trim(field).empty();
                });
            double thickness = 0.0;
            if (fields.size() < 2 || extraData ||
                !parseFiniteAbaqusDouble(fields[1], thickness) || thickness <= 0.0) {
                std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS has invalid data row '"
                          << line << "'\n";
                continue;
            }
            std::vector<Node*> nodes;
            if (!findNodes(fields[0], nodes)) continue;
            for (Node* node : nodes) node->setNodalThickness(thickness);
            continue;
        }

        int intervals = 0;
        int increment = 1;
        const bool extraData = fields.size() > 4 &&
            std::any_of(fields.begin() + 4, fields.end(), [](const std::string& field) {
                return !trim(field).empty();
            });
        if (fields.size() < 4 || extraData || !parseSetId(fields[2], intervals) ||
            !parseSetId(fields[3], increment) || intervals <= 0 || increment <= 0) {
            std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS, GENERATE has invalid data row '"
                      << line << "'\n";
            continue;
        }

        std::vector<Node*> firstBound;
        std::vector<Node*> lastBound;
        if (!findNodes(fields[0], firstBound) || !findNodes(fields[1], lastBound)) continue;
        const std::size_t pairCount = std::min(firstBound.size(), lastBound.size());
        std::vector<std::pair<Node*, double>> genValues;
        bool validRow = true;
        for (std::size_t pair = 0; pair < pairCount && validRow; ++pair) {
            Node* firstNode = firstBound[pair];
            Node* lastNode = lastBound[pair];
            const auto firstThk = firstNode->nodalThickness();
            const auto lastThk = lastNode->nodalThickness();
            const long long lastId = static_cast<long long>(firstNode->externalId()) +
                                           static_cast<long long>(intervals) * increment;
            if (!firstThk || !lastThk ||
                lastId != lastNode->externalId()) {
                std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS, GENERATE requires "
                          << "predefined bounding thicknesses and matching node-number increments\n";
                validRow = false;
                break;
            }
            for (int interval = 1; interval < intervals; ++interval) {
                const long long genId =
                    static_cast<long long>(firstNode->externalId()) +
                    static_cast<long long>(interval) * increment;
                if (genId > std::numeric_limits<int>::max()) {
                    validRow = false;
                    break;
                }
                Node* node = part->findDeclaredNodeByInputId(static_cast<int>(genId));
                if (!node) {
                    std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS, GENERATE in Part '"
                              << part->name() << "' references missing INP node "
                              << genId << '\n';
                    validRow = false;
                    break;
                }
                const double ratio = static_cast<double>(interval) / intervals;
                const double value = *firstThk + ratio * (*lastThk - *firstThk);
                if (!std::isfinite(value) || value <= 0.0) {
                    std::cerr << "[Abaqus_Reader] WARNING: *NODAL THICKNESS, GENERATE produced "
                              << "a non-positive or non-finite value\n";
                    validRow = false;
                    break;
                }
                genValues.emplace_back(node, value);
            }
        }
        if (validRow)
            for (const auto& [node, thickness] : genValues) node->setNodalThickness(thickness);
    }
}

// 触发时机：processKeyword() 遇到 *ELEMENT；每条有效连接数据在当前 Part 创建单元。
void Abaqus_Reader::handleElement(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string type = toUpper(rec.option("TYPE", "CPS4"));
    const std::string elsetName = rec.option("ELSET");
    Part& part = elementPart(model, ctx);
    // 定义 Part 的连接就是同 Part 的局部节点号，无需全局翻译。
    const bool definition = part.isDefinition();
    ElementSet* set = elsetName.empty() ? nullptr : &createElementSet(model, ctx, elsetName);
    const auto count = connectivityNodeCount(type);
    const auto hasNode = [](const std::string& field) { return !field.empty(); };
    int created = 0;
    int skipped = 0;

    // 每条 *ELEMENT 数据行对应一个单元；行尾逗号可能表示连接数据续行。
    for (std::size_t row = 0; row < rec.rawLines.size(); ++row) {
        auto f = splitComma(rec.rawLines[row]);
        int id = 0;
        if (!parseSetId(f.front(), id)) continue;
        int slots = static_cast<int>(std::count_if(f.begin() + 1, f.end(), hasNode));
        // 连接器第二端留空时表示接地，行尾逗号在这里不是续行标记。
        while (type != "CONN3D2" && row + 1 < rec.rawLines.size() && rec.rawLines[row].back() == ',' &&
               (count.maximum == 0 || slots < count.maximum)) {
            f.pop_back();
            const auto tail = splitComma(rec.rawLines[++row]);
            slots += static_cast<int>(std::count_if(tail.begin(), tail.end(), hasNode));
            f.insert(f.end(), tail.begin(), tail.end());
        }
        std::vector<int> conn;
        conn.reserve(static_cast<std::size_t>(slots));
        bool connOk = true;
        // 解析单元连接节点：普通节点号属于当前 Part/网格；
        // Assembly 级连接单元（例如 CONN3D2）也可用 InstanceName.NodeId 跨实例连接。
        for (size_t i = 1; i < f.size(); ++i) {
            if (f[i].empty()) continue;
            int nid = 0;
            if (parseSetId(f[i], nid)) {
                // 纯数字节点号按当前网格解释；定义 Part 保留局部号，
                // 计算网格则映射为模型全局号。
                conn.push_back(definition ? nid : globalNodeIdFor(model, ctx, nid));
                continue;
            }
            // 非纯数字标签尝试按 Assembly 实例限定格式解析，
            // 例如 Left.10 与 Right.20 可作为同一连接单元的两端。
            std::string qualified = f[i];
            stripQualifier(qualified, model.assembly().name());
            const auto separator = labelSeparator(qualified);
            const Instance* instance = ctx.inAssembly && separator != std::string::npos
                ? model.assembly().findInstance(qualified.substr(0, separator)) : nullptr;
            if (instance && instance->part() && parseSetId(qualified.substr(separator + 1), nid)) {
                // 跨实例引用必须通过指定实例的局部号映射到模型全局号。
                conn.push_back(globalNodeIdFor(model, ctx, nid, instance));
                continue;
            }
            // 无法解析的连接节点会使当前单元整行作废，避免生成不完整单元。
            std::cerr << "[Abaqus_Reader] WARNING: element " << id << " in '" << part.name()
                      << "' has invalid node reference '" << f[i] << "'\n";
            connOk = false;
            break;
        }
        if (!connOk) {
            ++skipped;
            continue;
        }
        auto elem = createElementByType(type, id, conn);
        if (!elem) {
            ++skipped;
            continue;
        }
        if (elem->category() == Element::Category::Connector && conn.size() == 1)
            elem->setConnectorGroundAtFirstEnd(f.size() > 1 && f[1].empty());
        part.addElement(std::move(elem));
        if (set) addSetId(ctx, *set, id, nullptr);
        ++created;
    }
    if (created > 0) {
        std::cout << "ELEMENT type=" << type
                  << " created=" << created
                  << (skipped ? " skipped=" + std::to_string(skipped) : "") << "\n";
    }
}

// 触发时机：processKeyword() 遇到 *ELGEN；根据已读入的种子单元生成后续单元。
void Abaqus_Reader::handleElgen(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    // Expand a seed element using Abaqus' first, number, element-increment,
    // node-increment form. The generated elements keep the seed type and
    // receive translated connectivity, which covers line and regular-grid
    // example meshes without introducing solver-specific state.
    Part& part = elementPart(model, ctx);
    const bool definition = part.isDefinition();
    const std::string elsetName = rec.option("ELSET");
    ElementSet* set = elsetName.empty() ? nullptr : &createElementSet(model, ctx, elsetName);
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 2) continue;
        int first = 0, number = 0, elemInc = 1, nodeInc = 1;
        if (!parseInt(f[0], first) || !parseInt(f[1], number) || number < 1) continue;
        if (f.size() > 2) parseInt(f[2], elemInc);
        if (f.size() > 3) parseInt(f[3], nodeInc);
        if (elemInc <= 0) continue; // 生成单元不能覆盖当前仍在使用的种子单元。
        Element* seed = part.findElement(first);
        if (!seed) continue;
        const std::vector<int> seedConn = seed->nodeIds();
        for (int i = 1; i < number; ++i) {
            const int id = first + i * elemInc;
            std::vector<int> conn;
            conn.reserve(seedConn.size());
            for (int nid : seedConn) {
                if (definition) {
                    // 定义 Part 的连接是局部号，直接加节点增量。
                    conn.push_back(nid + i * nodeInc);
                    continue;
                }
                // 其他作用域存的是全局号：先还原为局部号，加上增量后再翻译回去。
                const auto rev = ctx.nodeReferences.find(nid);
                const int local = rev != ctx.nodeReferences.end() ? rev->second.id : nid;
                conn.push_back(globalNodeIdFor(model, ctx, local + i * nodeInc));
            }
            auto elem = createElementByType(seed->type(), id, conn);
            if (!elem) continue;
            elem->setConnectorGroundAtFirstEnd(seed->connectorGroundAtFirstEnd());
            part.addElement(std::move(elem));
            if (set) addSetId(ctx, *set, id, nullptr);
        }
    }
}

// ---- Part / Instance / Assembly / Step / Model 集合 -----------------------
NodeSet& Abaqus_Reader::createNodeSet(FemModle& model, const Context& ctx,
                                      const std::string& name) {
    if (auto* instance = ctx.currentInstance)
        return instance->sets().createNodeSet(name, instance, Set::Scope::Instance, instance->name());
    if (ctx.currentPart) return ctx.currentPart->createNodeSet(name);
    if (ctx.inAssembly) {
        auto& assembly = model.assembly();
        return assembly.sets().createNodeSet(name, &assembly, Set::Scope::Assembly, assembly.name());
    }
    if (ctx.currentStepIndex >= 0) {
        auto* step = model.steps()[static_cast<std::size_t>(ctx.currentStepIndex)];
        return step->sets().createNodeSet(name, step, Set::Scope::Step, step->name());
    }
    return model.createNodeSet(name);
}

ElementSet& Abaqus_Reader::createElementSet(FemModle& model, const Context& ctx,
                                            const std::string& name) {
    if (auto* instance = ctx.currentInstance)
        return instance->sets().createElementSet(name, instance, Set::Scope::Instance, instance->name());
    if (ctx.currentPart) return ctx.currentPart->createElementSet(name);
    if (ctx.inAssembly) {
        auto& assembly = model.assembly();
        return assembly.sets().createElementSet(name, &assembly, Set::Scope::Assembly, assembly.name());
    }
    if (ctx.currentStepIndex >= 0) {
        auto* step = model.steps()[static_cast<std::size_t>(ctx.currentStepIndex)];
        return step->sets().createElementSet(name, step, Set::Scope::Step, step->name());
    }
    return model.createElementSet(name);
}

namespace {
bool parseSetId(const std::string& value, int& id) {
    const auto* end = value.data() + value.size();
    const auto* start = value.data();
    if (!value.empty() && value.front() == '+') ++start;
    const auto result = std::from_chars(start, end, id);
    return result.ec == std::errc{} && result.ptr == end;
}

bool parseFiniteAbaqusDouble(std::string value, double& result) {
    std::replace(value.begin(), value.end(), 'D', 'E');
    std::replace(value.begin(), value.end(), 'd', 'e');
    char* end = nullptr;
    result = std::strtod(value.c_str(), &end);
    return end != value.c_str() && end == value.c_str() + value.size() &&
           std::isfinite(result);
}

const Set* findSet(const SetCollection& sets, const std::string& name, bool isNodeSet) {
    if (isNodeSet) return sets.findNodeSet(name);
    return sets.findElementSet(name);
}
} // namespace

const Set* Abaqus_Reader::findSetReference(FemModle& model, const Context& ctx,
                                         const std::string& name, bool isNodeSet,
                                         const Instance* instance) const {
    if (!instance) instance = ctx.currentInstance;
    if (instance)
        return isNodeSet ? static_cast<const Set*>(instance->findNodeSet(name)) :
                           instance->findElementSet(name);
    if (ctx.currentPart) return findSet(ctx.currentPart->sets(), name, isNodeSet);
    if (ctx.inAssembly) return findSet(model.assembly().sets(), name, isNodeSet);
    if (ctx.currentStepIndex >= 0) {
        const auto* step = model.steps()[static_cast<std::size_t>(ctx.currentStepIndex)];
        if (const auto* set = findSet(step->sets(), name, isNodeSet)) return set;
        if (const auto* set = findSet(model.assembly().sets(), name, isNodeSet)) return set;
    }
    return findSet(model.sets(), name, isNodeSet);
}

void Abaqus_Reader::addSetId(const Context& ctx, Set& set, int id, const Instance* instance) {
    auto scope = Set::MeshScope::Owner;
    if (!instance) {
        switch (set.scope()) {
        case Set::Scope::Model:
            scope = Set::MeshScope::Model;
            break;
        case Set::Scope::Assembly:
            scope = Set::MeshScope::Assembly;
            break;
        case Set::Scope::Step:
            scope = ctx.hasAssembly ? Set::MeshScope::Assembly : Set::MeshScope::Model;
            break;
        default:
            break; // Part / Instance 集合沿用 Owner，由集合所属对象确定网格。
        }
    }
    set.add({id, instance, scope});
}

void Abaqus_Reader::addSetReference(FemModle& model, Context& ctx, Set& set, bool isNodeSet,
                                    const std::string& token, const Instance* defaultInstance) {
    if (token.empty()) return;
    const Instance* instance = defaultInstance;
    std::string label = token;
    const bool asmScope = stripQualifier(label, model.assembly().name());
    const auto separator = labelSeparator(label);
    if (separator != std::string::npos && (ctx.inAssembly || ctx.currentStepIndex >= 0)) {
        if (const auto* qualified = model.assembly().findInstance(label.substr(0, separator))) {
            instance = qualified;
            label.erase(0, separator + 1);
        }
    }

    int id = 0;
    if (parseSetId(label, id)) {
        if (asmScope && !instance) set.add({id, nullptr, Set::MeshScope::Assembly});
        else addSetId(ctx, set, id, instance);
        return;
    }

    const auto* source = asmScope && !instance ?
        findSet(model.assembly().sets(), label, isNodeSet) :
        findSetReference(model, ctx, label, isNodeSet, instance);
    if (!source) {
        set.addUnresolvedReference(token);
        std::cerr << "[Abaqus_Reader] WARNING: *" << set.kind() << " '" << set.name()
                  << "' in '" << set.ownerName() << "': unknown member '" << token << "'\n";
        return;
    }
    if (source == &set) return;
    for (const auto& reference : source->unresolvedReferences()) set.addUnresolvedReference(reference);
    for (auto member : source->members()) {
        if (!member.instance && member.meshScope == Set::MeshScope::Owner)
            member.instance = instance;
        set.add(member);
    }
}

void Abaqus_Reader::readSetMembers(const KeywordRecord& rec, FemModle& model, Context& ctx,
                                    Set& set, bool isNodeSet) {
    const Instance* instance = nullptr;
    const std::string instName = rec.option("INSTANCE");
    if (!instName.empty()) {
        if (ctx.inAssembly || ctx.currentStepIndex >= 0)
            instance = model.assembly().findInstance(instName);
        if (!instance || !instance->part()) {
            set.addUnresolvedReference("INSTANCE=" + instName);
            std::cerr << "[Abaqus_Reader] WARNING: *" << set.kind() << " '" << set.name()
                      << "': invalid INSTANCE='" << instName << "'\n";
            return;
        }
    }

    const bool generate = rec.hasOption("GENERATE");
    for (const auto& line : rec.rawLines) {
        const auto fields = splitComma(line);
        if (!generate) {
            for (const auto& token : fields) addSetReference(model, ctx, set, isNodeSet, token, instance);
            continue;
        }
        int first = 0, last = 0, increment = 1;
        if (fields.size() < 2 || !parseSetId(fields[0], first) || !parseSetId(fields[1], last) ||
            (fields.size() > 2 && !fields[2].empty() && !parseSetId(fields[2], increment)) ||
            (fields.size() > 3 && std::any_of(fields.begin() + 3, fields.end(),
                                             [](const auto& field) { return !field.empty(); })) ||
            first <= 0 || increment <= 0 || last < first) {
            set.addUnresolvedReference("GENERATE: " + line);
            std::cerr << "[Abaqus_Reader] WARNING: *" << set.kind() << " '" << set.name()
                      << "': invalid GENERATE row '" << line << "'\n";
            continue;
        }
        // 容错扩展：last 作为上界，不要求步长恰好落在 last；
        // 例如 1, 10, 2 会生成 1、3、5、7、9。
        for (long long id = first; id <= last; id += increment)
            addSetId(ctx, set, static_cast<int>(id), instance);
    }
}

void Abaqus_Reader::handleNset(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NSET");
    if (name.empty() || rec.hasOption("SURFACE")) { recordUnknown(rec); return; }
    auto& set = createNodeSet(model, ctx, name);
    const std::string elsetName = rec.option("ELSET");
    if (elsetName.empty()) {
        readSetMembers(rec, model, ctx, set, true);
        return;
    }

    const Instance* qualInst = nullptr;
    std::string label = elsetName;
    if (rec.hasOption("GENERATE") || !rec.rawLines.empty()) {
        set.addUnresolvedReference("invalid data or GENERATE with ELSET=" + elsetName);
        return;
    }
    const bool asmScope = stripQualifier(label, model.assembly().name());
    const auto separator = labelSeparator(label);
    if (separator != std::string::npos && (ctx.inAssembly || ctx.currentStepIndex >= 0)) {
        qualInst = model.assembly().findInstance(label.substr(0, separator));
        if (qualInst) label = label.substr(separator + 1);
    }
    const Set* elements = asmScope && !qualInst ? model.assembly().sets().findElementSet(label) :
                          findSetReference(model, ctx, label, false, qualInst);
    if (!elements) {
        set.addUnresolvedReference("ELSET=" + elsetName);
        std::cerr << "[Abaqus_Reader] WARNING: *NSET '" << name
                  << "': ELSET '" << elsetName << "' not found\n";
        return;
    }
    if (!elements->unresolvedReferences().empty()) {
        for (const auto& reference : elements->unresolvedReferences())
            set.addUnresolvedReference("ELSET=" + elsetName + ": " + reference);
        return;
    }

    for (const auto& member : elements->members()) {
        const auto* part = model.setMemberPart(*elements, member);
        const auto* element = part ? part->findElement(member.id) : nullptr;
        if (!element) {
            set.addUnresolvedReference(elsetName + "." + std::to_string(member.id));
            std::cerr << "[Abaqus_Reader] WARNING: *NSET '" << name
                      << "': ELSET '" << elsetName << "' references missing element " << member.id << "\n";
            continue;
        }
        for (int id : element->nodeIds()) {
            if (part->isDefinition()) {
                set.add(id);
                continue;
            }
            const auto node = ctx.nodeReferences.find(id);
            if (node != ctx.nodeReferences.end()) set.add(node->second);
            else set.addUnresolvedReference("model node " + std::to_string(id) + " from " + elsetName);
        }
    }
}

void Abaqus_Reader::handleElset(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("ELSET");
    if (name.empty()) { recordUnknown(rec); return; }
    auto& set = createElementSet(model, ctx, name);
    readSetMembers(rec, model, ctx, set, false);
}

void Abaqus_Reader::finalizeCurrentMaterial(FemModle& model, Context& ctx) {
    if (!ctx.currentMaterial) return;

    const auto& definition = *ctx.currentMaterial;
    for (const auto& warning : definition.warnings)
        std::cerr << "[Abaqus_Reader] WARNING: *MATERIAL '" << definition.name
                  << "': " << warning << '\n';

    std::string error;
    auto material = MaterialFactory::create(definition, error);
    if (!material) {
        std::cerr << "[Abaqus_Reader] WARNING: *MATERIAL '" << definition.name
                  << "' was not registered: " << error << '\n';
    } else {
        model.addMaterial(std::move(material));
    }
    ctx.currentMaterial.reset();
}

void Abaqus_Reader::handleMaterial(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    // Abaqus ends a material block when the next *MATERIAL begins.
    finalizeCurrentMaterial(model, ctx);

    if (ctx.currentPart) {
        std::cerr << "[Abaqus_Reader] WARNING: *MATERIAL is model-level and must appear outside *PART; block ignored\n";
        recordUnknown(rec);
        return;
    }

    const std::string name = rec.option("NAME");
    if (name.empty()) {
        recordUnknown(rec);
        return;
    }

    ctx.currentMaterial.emplace();
    ctx.currentMaterial->name = name;
}

void Abaqus_Reader::handleElastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *ELASTIC without *MATERIAL\n";
        return;
    }

    auto& definition = *ctx.currentMaterial;
    const std::string type = toUpper(rec.option("TYPE", "ISO"));
    if (type != "ISO" && type != "ISOTROPIC") {
        definition.errors.push_back("*ELASTIC, TYPE=" + rec.option("TYPE") +
                                    " is not supported (only isotropic elasticity is implemented)");
        return;
    }
    if (rec.rawLines.empty()) {
        definition.errors.push_back("*ELASTIC has no data line");
        return;
    }
    if (rec.rawLines.size() != 1) {
        definition.errors.push_back("temperature/field-dependent *ELASTIC tables are not supported");
        return;
    }

    const auto fields = splitComma(rec.rawLines.front());
    double young = 0.0;
    double poisson = 0.0;
    const bool extraData = fields.size() > 2 &&
        std::any_of(fields.begin() + 2, fields.end(),
                    [](const std::string& field) { return !trim(field).empty(); });
    if (fields.size() < 2 || extraData ||
        !parseDouble(fields[0], young) || !std::isfinite(young) ||
        !parseDouble(fields[1], poisson) || !std::isfinite(poisson)) {
        definition.errors.push_back("*ELASTIC requires finite isotropic data: Young's modulus, Poisson ratio");
        return;
    }
    definition.elastic = std::array<double, 2>{young, poisson};
}

void Abaqus_Reader::handleHyperelastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *HYPERELASTIC without *MATERIAL\n";
        return;
    }

    auto& definition = *ctx.currentMaterial;
    const std::string subtype = toUpper(rec.option("TYPE"));
    using Model = MaterialDefinition::HyperelasticModel;
    if (rec.hasOption("HENCKY") || subtype == "HENCKY")
        definition.hyperelastic = Model::Hencky;
    else if (rec.hasOption("NEO HOOKE") || rec.hasOption("NEO-HOOKE") ||
             subtype == "NEO HOOKE" || subtype == "NEO-HOOKE")
        definition.hyperelastic = Model::NeoHookean;
    else if (rec.hasOption("MOONEY-RIVLIN") || rec.hasOption("MOONEY RIVLIN") ||
             subtype == "MOONEY-RIVLIN" || subtype == "MOONEY RIVLIN")
        definition.hyperelastic = Model::MooneyRivlin;
    else if (rec.hasOption("OGDEN") || subtype == "OGDEN")
        definition.hyperelastic = Model::Ogden;
    else
        definition.hyperelastic = Model::Generic;

    if (!rec.rawLines.empty())
        definition.warnings.push_back(
            "*HYPERELASTIC constants are not yet stored/evaluated by the current material implementation");
}

void Abaqus_Reader::handleSuperelastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *SUPERELASTIC without *MATERIAL\n";
        return;
    }

    auto& definition = *ctx.currentMaterial;
    if (definition.superelastic) {
        definition.errors.push_back("duplicate *SUPERELASTIC definition");
        return;
    }
    if (rec.rawLines.size() != 2) {
        definition.errors.push_back(
            "*SUPERELASTIC requires two data lines (8 material values and 3 temperature values)");
        return;
    }

    SuperelasticParameters parameters;

    // 兼容 NONASSOCIATED 和带空格的旧写法 NON ASSOCIATED。
    const bool longOpt = rec.hasOption("NONASSOCIATED");
    const bool legacyOpt = rec.hasOption("NON ASSOCIATED");
    if (longOpt && legacyOpt) {
        definition.errors.push_back(
            "*SUPERELASTIC specifies both NONASSOCIATED option spellings");
        return;
    }
    if (longOpt || legacyOpt) {
        const std::string value = longOpt
            ? rec.option("NONASSOCIATED") : rec.option("NON ASSOCIATED");
        double volStrain = 0.0;
        if (!parseFiniteAbaqusDouble(value, volStrain)) {
            definition.errors.push_back(
                "*SUPERELASTIC NONASSOCIATED must be a finite volumetric transformation strain");
            return;
        }
        parameters.volumetricTransformationStrain = volStrain;
    }

    if (rec.hasOption("SHAPE SET FIELD")) {
        int fieldVar = 0;
        if (!parseSetId(rec.option("SHAPE SET FIELD"), fieldVar) || fieldVar <= 0) {
            definition.errors.push_back(
                "*SUPERELASTIC SHAPE SET FIELD must be a positive user field number");
            return;
        }
        parameters.shapeSetFieldVariable = fieldVar;
    }

    const auto firstLine = splitComma(rec.rawLines[0]);
    const auto secondLine = splitComma(rec.rawLines[1]);
    // 跳过尾部空字段，检查规定列数之后是否还有数据。
    const auto hasExtra = [](const std::vector<std::string>& fields,
                                          std::size_t firstExtra) {
        return fields.size() > firstExtra &&
            std::any_of(fields.begin() + static_cast<std::ptrdiff_t>(firstExtra), fields.end(),
                        [](const std::string& field) { return !trim(field).empty(); });
    };

    std::array<double, 8> firstVals{};
    if (firstLine.size() < firstVals.size() ||
        hasExtra(firstLine, firstVals.size())) {
        definition.errors.push_back(
            "*SUPERELASTIC first data line requires exactly eight values");
        return;
    }
    for (std::size_t i = 0; i < firstVals.size(); ++i) {
        if (!parseFiniteAbaqusDouble(firstLine[i], firstVals[i])) {
            definition.errors.push_back(
                "*SUPERELASTIC first data line contains invalid or non-finite data");
            return;
        }
    }

    if (secondLine.size() < 3 || hasExtra(secondLine, 4)) {
        definition.errors.push_back(
            "*SUPERELASTIC second data line requires three values, or four with SHAPE SET FIELD");
        return;
    }
    double* secondVals[] = {
        &parameters.referenceTemperature,
        &parameters.loadingStressTemperatureSlope,
        &parameters.unloadingStressTemperatureSlope
    };
    for (std::size_t i = 0; i < 3; ++i) {
        if (!parseFiniteAbaqusDouble(secondLine[i], *secondVals[i])) {
            definition.errors.push_back(
                "*SUPERELASTIC second data line contains invalid or non-finite data");
            return;
        }
    }

    const bool hasFourth = secondLine.size() > 3 && !trim(secondLine[3]).empty();
    if (parameters.shapeSetFieldVariable) {
        double trigger = 0.0;
        if (!hasFourth ||
            !parseFiniteAbaqusDouble(secondLine[3], trigger)) {
            definition.errors.push_back(
                "*SUPERELASTIC with SHAPE SET FIELD requires a finite fourth data value");
            return;
        }
        parameters.shapeSetFieldTriggerValue = trigger;
    } else if (hasFourth) {
        double oldTrigger = 0.0;
        if (!parseFiniteAbaqusDouble(secondLine[3], oldTrigger)) {
            definition.errors.push_back(
                "*SUPERELASTIC fourth data value must be finite");
            return;
        }
        // Keep accepting older decks that append this value, but do not apply
        // shape setting unless SHAPE SET FIELD identifies the driving variable.
        parameters.shapeSetFieldTriggerValue = oldTrigger;
        definition.warnings.push_back(
            "*SUPERELASTIC fourth data value is retained but inactive without SHAPE SET FIELD");
    }

    parameters.martensiteYoung = firstVals[0];
    parameters.martensitePoisson = firstVals[1];
    parameters.uniaxialTransformationStrain = firstVals[2];
    parameters.tensileLoadingStartStress = firstVals[3];
    parameters.tensileLoadingEndStress = firstVals[4];
    parameters.tensileUnloadingStartStress = firstVals[5];
    parameters.tensileUnloadingEndStress = firstVals[6];
    parameters.compressionLoadingStartStress = firstVals[7];

    if (parameters.martensiteYoung <= 0.0 ||
        parameters.martensitePoisson <= -1.0 || parameters.martensitePoisson >= 0.5 ||
        parameters.uniaxialTransformationStrain <= 0.0 ||
        parameters.tensileLoadingStartStress <= 0.0 ||
        parameters.tensileLoadingEndStress <= parameters.tensileLoadingStartStress ||
        parameters.tensileUnloadingStartStress <= parameters.tensileUnloadingEndStress ||
        parameters.tensileUnloadingEndStress <= 0.0 ||
        parameters.compressionLoadingStartStress <= 0.0) {
        definition.errors.push_back(
            "*SUPERELASTIC has physically invalid modulus, Poisson ratio, transformation "
            "strain, or transformation stress ordering");
        return;
    }

    definition.superelastic = std::move(parameters);
}

void Abaqus_Reader::handlePlastic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *PLASTIC without *MATERIAL\n";
        return;
    }
    if (rec.rawLines.empty()) {
        ctx.currentMaterial->errors.push_back("*PLASTIC has no hardening data");
        return;
    }

    ctx.currentMaterial->plastic = true;
    if (labelKey(rec.option("HARDENING", "ISOTROPIC")) != "ISOTROPIC" ||
        rec.hasOption("RATE") || rec.option("DEPENDENCIES", "0") != "0") {
        ctx.currentMaterial->warnings.push_back("only rate-independent isotropic *PLASTIC is available for S4R");
        return;
    }
    auto& table = ctx.currentMaterial->isotropicHardening;
    for (const auto& line : rec.rawLines) {
        auto fields = splitComma(line);
        while (!fields.empty() && fields.back().empty()) fields.pop_back();
        double yield = 0.0, strain = 0.0;
        if (fields.size() < 2 || !parseFiniteAbaqusDouble(fields[0], yield) ||
            !parseFiniteAbaqusDouble(fields[1], strain) || yield <= 0.0 ||
            (table.empty() ? strain != 0.0 : strain <= table.back()[1] || yield < table.back()[0])) {
            ctx.currentMaterial->errors.push_back("invalid or decreasing isotropic *PLASTIC hardening table");
            return;
        }
        if (fields.size() > 2) {
            ctx.currentMaterial->warnings.push_back("temperature-dependent *PLASTIC is unavailable for S4R");
            table.clear();
            return;
        }
        table.push_back({yield, strain});
    }
}

void Abaqus_Reader::handleDensity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *DENSITY without *MATERIAL\n";
        return;
    }
    auto& definition = *ctx.currentMaterial;
    if (rec.rawLines.empty()) {
        definition.errors.push_back("*DENSITY has no data line");
        return;
    }
    if (rec.rawLines.size() != 1) {
        definition.errors.push_back("temperature/field-dependent *DENSITY tables are not supported");
        return;
    }
    const auto fields = splitComma(rec.rawLines.front());
    double density = 0.0;
    const bool extraData = fields.size() > 1 &&
        std::any_of(fields.begin() + 1, fields.end(),
                    [](const std::string& field) { return !trim(field).empty(); });
    if (fields.empty() || extraData ||
        !parseDouble(fields[0], density) || !std::isfinite(density)) {
        definition.errors.push_back("*DENSITY requires one finite constant value");
        return;
    }
    definition.density = density;
}

void Abaqus_Reader::handleSolidSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    double thickness = 1.0;
    if (!rec.rawLines.empty()) {
        const auto f = splitComma(rec.rawLines.front());
        if (!f.empty()) parseDouble(f[0], thickness);
    }
    auto solid = std::make_unique<SolidSection>(
        rec.option("ELSET"), rec.option("MATERIAL"), thickness);
    solid->setControl(rec.option("CONTROLS"));
    if (ctx.coupled) solid->setOrder(ctx.orderTwo.count(labelKey(solid->control()))!=0);
    registerSection(model, ctx, std::move(solid));
}

void Abaqus_Reader::handleShellSection(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const bool composite = rec.hasOption("COMPOSITE");
    const bool nodalThk = rec.hasOption("NODAL THICKNESS");
    // 截面积分规则用于确定各层默认的厚度积分点数。
    const std::string intRule =
        Reader_KeyFile::toUpper(Reader_KeyFile::trim(rec.option("SECTION INTEGRATION", "SIMPSON")));
    if (intRule != "SIMPSON" && intRule != "GAUSS") {
        std::cerr << "[Abaqus_Reader] ERROR: unsupported *SHELL SECTION integration rule '"
                  << intRule << "'\n";
        recordUnknown(rec);
        return;
    }
    if (nodalThk && rec.hasOption("SHELL THICKNESS")) {
        std::cerr << "[Abaqus_Reader] ERROR: *SHELL SECTION cannot combine NODAL THICKNESS "
                      "and SHELL THICKNESS\n";
        recordUnknown(rec);
        return;
    }

    auto section = std::make_unique<ShellSection>(rec.option("ELSET"), composite);
    // 截面积分与接触几何共用同一参考面偏置，单位为壳厚。
    if (rec.hasOption("OFFSET")) {
        const auto value = toUpper(trim(rec.option("OFFSET")));
        double offset = 0.;
        if (value == "SPOS") offset = .5;
        else if (value == "SNEG") offset = -.5;
        else if (!parseFiniteAbaqusDouble(value, offset))
            throw std::runtime_error("invalid *SHELL SECTION OFFSET: " + value);
        section->setOffset(offset);
    }
    section->setMaterialName(rec.option("MATERIAL"));
    section->setUsesNodalThickness(nodalThk);
    section->setIntegrationRule(intRule == "GAUSS"
        ? ShellSection::IntegrationRule::Gauss : ShellSection::IntegrationRule::Simpson);

    if (!composite) {
        if (rec.rawLines.empty()) {
            std::cerr << "[Abaqus_Reader] WARNING: *SHELL SECTION has no thickness data line\n";
        } else {
            const auto fields = splitComma(rec.rawLines.front());
            double nomThk = 0.0;
            if (fields.empty() || !parseFiniteAbaqusDouble(fields.front(), nomThk) ||
                nomThk <= 0.0) {
                std::cerr << "[Abaqus_Reader] WARNING: *SHELL SECTION has invalid thickness data '"
                          << rec.rawLines.front() << "'\n";
            } else {
                // Abaqus ignores this scalar when NODAL THICKNESS is active,
                // but retaining it preserves a valid nominal section value.
                section->setThickness(nomThk);
                int nIntPts = intRule == "GAUSS" ? 3 : 5;
                if (fields.size() > 1 && !fields[1].empty() &&
                    (!parseSetId(fields[1], nIntPts) || nIntPts <= 0)) {
                    std::cerr << "[Abaqus_Reader] WARNING: *SHELL SECTION has invalid "
                                 "through-thickness integration-point count '"
                              << fields[1] << "'\n";
                    recordUnknown(rec);
                    return;
                }
                section->setIntegrationPointsThroughThickness(nIntPts);
            }
        }
    } else {
        for (const auto& line : rec.rawLines) {
            const auto fields = splitComma(line);
            double plyThk = 0.0;
            int nIntPts = intRule == "GAUSS" ? 2 : 3;
            if (fields.size() < 3 ||
                !parseFiniteAbaqusDouble(fields[0], plyThk) || plyThk <= 0.0 ||
                (!fields[1].empty() && !parseSetId(fields[1], nIntPts)) ||
                nIntPts <= 0 || fields[2].empty()) {
                std::cerr << "[Abaqus_Reader] WARNING: *SHELL SECTION has invalid composite ply row '"
                          << line << "'\n";
                continue;
            }
            double angle = 0.0;
            std::string orient;
            if (fields.size() > 3 && !fields[3].empty() &&
                !parseFiniteAbaqusDouble(fields[3], angle)) {
                orient = fields[3];
            }
            const std::string plyName = fields.size() > 4 ? fields[4] : std::string{};
            section->addLayer(plyThk, nIntPts, fields[2], angle, plyName,
                              orient);
        }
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
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *EOS without *MATERIAL\n";
        return;
    }
    auto& definition = *ctx.currentMaterial;
    definition.hasEquationOfState = true;
    definition.equationOfStateType = toUpper(rec.option("TYPE", "IDEAL GAS"));
    for (const auto& line : rec.rawLines) {
        for (const auto& token : splitComma(line)) {
            if (trim(token).empty()) continue;
            double value = 0.0;
            if (!parseDouble(token, value) || !std::isfinite(value)) {
                definition.errors.push_back("*EOS contains invalid numeric data");
                return;
            }
            definition.equationOfStateValues.push_back(value);
        }
    }
    if (definition.equationOfStateValues.empty())
        definition.errors.push_back("*EOS has no numeric data");
}

void Abaqus_Reader::handleViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)model;
    if (!ctx.currentMaterial) {
        std::cerr << "[Abaqus_Reader] WARNING: *VISCOSITY without *MATERIAL\n";
        return;
    }
    auto& definition = *ctx.currentMaterial;
    definition.hasViscosity = true;
    definition.viscosityDefinition = toUpper(rec.option("DEFINITION", "NEWTONIAN"));
    for (const auto& line : rec.rawLines) {
        for (const auto& token : splitComma(line)) {
            if (trim(token).empty()) continue;
            double value = 0.0;
            if (!parseDouble(token, value) || !std::isfinite(value)) {
                definition.errors.push_back("*VISCOSITY contains invalid numeric data");
                return;
            }
            definition.viscosityValues.push_back(value);
        }
    }
    if (definition.viscosityValues.empty())
        definition.errors.push_back("*VISCOSITY has no numeric data");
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
    if (ctx.currentInstance) {
        section->setInstanceScope(ctx.currentInstance);
        ctx.currentInstance->part()->addSection(std::move(section));
    } else if (ctx.currentPart) {
        ctx.currentPart->addSection(std::move(section));
    } else {
        if (ctx.inAssembly) section->setAssemblyScoped();
        model.addSection(std::move(section));
    }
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

void Abaqus_Reader::handleAdapt(const KeywordRecord& rec, FemModle& model, const Context& ctx) {
    if (!model.steps().empty() || ctx.currentPart || ctx.currentInstance ||
        ctx.inAssembly || ctx.discardInstance)
        throw std::runtime_error("place the adaptivity card at model level before the first STEP");

    AdaptConfig cfg;
    cfg.instName = trim(rec.option("INSTANCE"));
    cfg.elset = trim(rec.option("ELSET"));
    cfg.stepName = trim(rec.option("STEP"));
    if (cfg.instName.empty() || cfg.elset.empty() ||
        (rec.hasOption("STEP") && cfg.stepName.empty()))
        throw std::runtime_error("INSTANCE and ELSET are required and STEP cannot be blank");
    for (const auto& [key, value] : rec.options) {
        if (key != "INSTANCE" && key != "ELSET" && key != "STEP")
            throw std::runtime_error("unknown adaptivity option " + key);
    }

    for (const auto& line : rec.rawLines) {
        const auto cols = splitComma(line);
        const std::string key = toUpper(trim(cols.front()));
        if (key == "FREQUENCY" || key == "MAX LEVEL") {
            int& option = key == "FREQUENCY" ? cfg.freq : cfg.maxLevel;
            if (option != 0 || cols.size() != 2)
                throw std::runtime_error("expected one positive integer for " + key);
            const char* first = cols[1].data();
            const char* last = first + cols[1].size();
            if (first != last && *first == '+') ++first;
            const auto num = std::from_chars(first, last, option);
            if (num.ec != std::errc{} || num.ptr != last || option < 1)
                throw std::runtime_error("expected one positive integer for " + key);
            continue;
        }
        const bool coarse = key == "COARSEN THRESHOLD";
        if ((!coarse && key != "CRITERION") || cols.size() != 3)
            throw std::runtime_error("invalid adaptivity data line '" + line + "'");
        double value;
        const std::string method = toUpper(trim(cols[1]));
        const char* first = cols[2].data();
        const char* last = first + cols[2].size();
        if (first != last && *first == '+') ++first;
        const auto num = std::from_chars(first, last, value);
        if (num.ec != std::errc{} || num.ptr != last || !std::isfinite(value) || value <= 0.)
            throw std::runtime_error("expected a positive finite threshold for " + method);

        if (!coarse && method == "JACOBIAN RATIO") {
            if (cfg.jacRatio) throw std::runtime_error("duplicate JACOBIAN RATIO");
            cfg.jacRatio = value;
            continue;
        }
        const bool shell = method == "ANGLE CHANGE" || method == "THICKNESS CHANGE";
        const bool known = shell || (coarse ? method == "STRESS JUMP" || method == "PEEQ JUMP"
                                            : method == "MAX IP MISES" || method == "MAX IP PEEQ");
        if (!known) throw std::runtime_error("unsupported " + key + " method " + method);
        auto& rules = coarse ? cfg.coarsen : cfg.refine;
        for (const auto& rule : rules)
            if (rule.method == method) throw std::runtime_error("duplicate " + key + " method " + method);
        rules.push_back({method, value});
    }
    if (!cfg.freq || !cfg.maxLevel || cfg.refine.empty())
        throw std::runtime_error("FREQUENCY, MAX LEVEL and a refinement CRITERION are required");
    for (const auto& coarse : cfg.coarsen)
        for (const auto& refine : cfg.refine)
            if (coarse.method == refine.method && coarse.value >= refine.value)
                throw std::runtime_error("coarsening threshold must be below refinement threshold for " +
                                         coarse.method);
    model.adaptCfg_.push_back(std::move(cfg));
}

void Abaqus_Reader::handleBulkViscosity(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex < 0) {
        std::cerr << "[Abaqus_Reader] WARNING: *BULK VISCOSITY outside *STEP ignored\n";
        return;
    }
    BulkViscosity viscosity;
    if (!rec.rawLines.empty()) {
        const std::vector<std::string> fields = splitComma(rec.rawLines.front());
        double linear = 0.0;
        double quadratic = 0.0;

        // 给出数据行时，省略的系数取零，保留每列的含义。
        if (fields.size() > 0 && !fields[0].empty() &&
            (!parseDouble(fields[0], linear) || !std::isfinite(linear))) {
            throw std::runtime_error("invalid linear coefficient for *BULK VISCOSITY");
        }
        if (fields.size() > 1 && !fields[1].empty() &&
            (!parseDouble(fields[1], quadratic) || !std::isfinite(quadratic))) {
            throw std::runtime_error("invalid quadratic coefficient for *BULK VISCOSITY");
        }
        viscosity = BulkViscosity(linear, quadratic);
    }
    Step* step = model.steps()[static_cast<std::size_t>(ctx.currentStepIndex)];
    step->setBulkViscosity(std::make_unique<BulkViscosity>(viscosity));
}

void Abaqus_Reader::handleInteraction(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    auto inter = InteractionFactory::create(rec.name, rec.options, ctx.currentStepIndex, rec.rawLines);
    if (!inter) throw std::runtime_error("unregistered interaction keyword: "+rec.name);
    inter->setOptions(rec.options);
    if (rec.name == "CONTACT OUTPUT" && ctx.currentOutputRequestIndex >= 0) {
        Step& step = getOrCreateCurrentStep(model, ctx);
        step.addOutputVariableRequest(ctx.currentOutputRequestIndex,
            OutputVariableRequest{rec.name, rec.options, rec.rawLines});
    }
    if (Surface* surface = dynamic_cast<Surface*>(inter.get())) {
        surface->setScope(ctx.currentInstance, ctx.currentPart ? ctx.currentPart->name() : "");
    }
    if (auto* section = dynamic_cast<ConnectorSection*>(inter.get())) {
        Part* part = ctx.currentPart;
        if (part && part->isDefinition()) {
            section->setSourcePartName(part->name());
            part = nullptr;
        }
        section->setScope(part, ctx.currentInstance, ctx.inAssembly);
    }
    model.addInteraction(std::move(inter));
}

void Abaqus_Reader::handleOrientation(const KeywordRecord& rec, FemModle& model) {
    const std::string name = rec.option("NAME", "Orientation-" +
                                        std::to_string(model.orientations().size() + 1));
    auto orient = std::make_unique<Orientation>(name);
    std::vector<std::vector<double>> rows;
    for (const auto& line : rec.rawLines) {
        std::vector<double> row;
        for (const auto& token : splitComma(line)) {
            double value = 0.0;
            if (parseDouble(token, value)) row.push_back(value);
        }
        if (!row.empty()) rows.push_back(std::move(row));
    }
    orient->setData(std::move(rows));
    model.addOrientation(std::move(orient));
}

void Abaqus_Reader::handleBoundary(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (ctx.currentStepIndex>=0 && toUpper(rec.option("OP"))=="NEW")
        model.steps().at(ctx.currentStepIndex)->clearPriorBC();
    const std::string type = toUpper(rec.option("TYPE", "DISPLACEMENT"));
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随 BC 保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.empty()) continue;
        const std::string& target = f[0];
        auto qualify = [&model](const std::string& text, std::string& assembly,
                          std::string& instance, std::string& set) {
            set = text;
            if (stripQualifier(set, model.assembly().name())) assembly = model.assembly().name();
            const auto separator = labelSeparator(set);
            if (separator == std::string::npos) return;
            const auto* owner = model.assembly().findInstance(set.substr(0, separator));
            if (!owner) return;
            instance = owner->name();
            set.erase(0, separator + 1);
        };
        std::string asmName, instName, setName;
        const std::string first = toUpper(f.size() > 1 ? f[1] : "");
        // 只声明分量范围。每个节点实际约束哪些分量由 nodeBCs 按求解槽判断。
        std::unique_ptr<BoundaryCondition> bc;
        if (first == "ENCASTRE" || first == "FIXED" || first == "PINNED") {
            const int last = first == "PINNED" ? Node::kNDofTrans : Node::kNDof;
            bc = std::make_unique<DisplacementBC>(target, 1, last, 0.0);
        } else {
            // 省略末分量时只约束首分量，不能把空列误当成 DOF 1。
            int d1, d2;
            double value = 0.;
            if (!parseInt(first, d1)) throw std::invalid_argument("unsupported boundary: " + line);
            d2 = d1;
            if (f.size()>2 && !f[2].empty() && !parseInt(f[2], d2))
                throw std::invalid_argument("invalid boundary range: " + line);
            if (d1<1 || d2<d1 || d2>Node::kMaxDof)
                throw std::invalid_argument("invalid boundary range: " + line);
            if (f.size()>3 && !f[3].empty()) value = inputValue(f[3]);
            if (type == "VELOCITY") bc = std::make_unique<VelocityBC>(target, d1, d2, value);
            else bc = std::make_unique<DisplacementBC>(target, d1, d2, value);
        }
        qualify(target, asmName, instName, setName);
        bc->setQualifiedTarget(asmName, instName, setName);
        bc->setAmplitudeName(ampName);
        storeBC(model, ctx, std::move(bc));
    }
}

void Abaqus_Reader::handleCload(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    if (toUpper(rec.option("OP")) == "NEW")
        storeLoad(model, ctx, std::make_unique<LoadReset>(rec.name));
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
    if (toUpper(rec.option("OP")) == "NEW")
        storeLoad(model, ctx, std::make_unique<LoadReset>(rec.name));
    const std::string ampName = rec.option("AMPLITUDE");   // AMPLITUDE= 引用随载荷保存
    for (const auto& line : rec.rawLines) {
        const auto f = splitComma(line);
        if (f.size() < 3) continue;
        double mag = 0.0;
        parseDouble(f[2], mag);
        auto load = std::make_unique<DistributedLoad>(f[0], toUpper(f[1]), mag, rec.name == "DSLOAD");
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
    const std::string autoName = "Amplitude-" + std::to_string(model.numAmplitudes() + 1);
    const std::string nameOption = rec.option("NAME");
    const std::string name = nameOption.empty() ? autoName : nameOption;
    const std::string defOpt = rec.option("DEFINITION");
    const std::string def = defOpt.empty() ? "TABULAR" : toUpper(defOpt);

    // 2. 读取定义级参数。
    //    fixedInterval 和 begin 只对 EQUALLY SPACED 有意义，smooth 是可选
    //    的平滑参数。先准备默认值，再针对当前定义检查必需参数。
    double interval = 0.0, begin = 0.0, smooth = 0.25;
    if (rec.hasOption("SMOOTH") && !rec.option("SMOOTH").empty()
        && !parseDouble(rec.option("SMOOTH"), smooth)) {
        std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                  << "': invalid SMOOTH value, using 0.25\n";
        smooth = 0.25;
    }
    if (def == "EQUALLY SPACED") {
        // Abaqus 要求固定间隔必须为正数。输入不完整时跳过该幅值，
        // 不能创建一个时间轴未定义的对象。
        parseDouble(rec.option("FIXED INTERVAL"), interval);
        if (interval <= 0.0) {
            std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                      << "': EQUALLY SPACED needs FIXED INTERVAL > 0 - skipped\n";
            return;
        }
        parseDouble(rec.option("BEGIN"), begin);
    }

    // 3. 根据 DEFINITION 创建具体的多态对象。
    //    工厂隐藏了各派生类的构造细节，读取器只负责选择类型和传递参数。
    auto amp = createAmplitude(def, name, interval, begin, smooth);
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
    auto readValues = [&]() {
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
        const auto values = readValues();
        for (std::size_t i = 0; i + 1 < values.size(); i += 2)
            tab->addPoint(values[i], values[i + 1]);
        if (values.size() % 2 != 0) {
            std::cerr << "[Abaqus_Reader] WARNING: *AMPLITUDE '" << name
                      << "': unmatched final TABULAR value ignored\n";
        }
    // 7. SMOOTH STEP 与 TABULAR 使用同样的数据布局，但由派生类负责
    //    后续的光滑阶跃求值，因此这里只负责完整保存点对。
    } else if (auto* sm = dynamic_cast<SmoothStepAmplitude*>(amp.get())) {
        const auto values = readValues();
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
    ctx.inAssembly = true;
    std::cout << "[Assembly] begin '" << name << "'\n";
}

void Abaqus_Reader::handleEndAssembly(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)rec;   // *END ASSEMBLY 无参数
    ctx.inAssembly = false;
    std::cout << "[Assembly] end '" << model.assembly().name() << "': "
              << model.assembly().instances().size() << " instance(s)\n";
}

// ---------------------------------------------------------------------------
// *INSTANCE 使用 NAME 标识实例，每个实例持有独立的计算 Part。
//   有 PART= 时从源 Part 复制网格。读取器也兼容无 PART= 时在实例块内定义网格。
//   实例块内的节点、单元和截面归入该计算 Part，集合按当前实例记录。
// 数据行（按 Abaqus 2016 手册，均可省略）：
//   第 1 行: dx, dy, dz                          实例平移量
//   第 2 行: a1,a2,a3, b1,b2,b3, t               绕轴 b 过点 a 转 t 度
// 创建实例前校验定位数据，在 *END INSTANCE 时将节点变换到装配坐标。
// ---------------------------------------------------------------------------
void Abaqus_Reader::handleInstance(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    const std::string name = rec.option("NAME");
    const auto reject = [&](const std::string& reason) {
        ctx.discardInstance = true;
        std::cerr << "[Abaqus_Reader] WARNING: *INSTANCE '" << name << "' ignored: " << reason << '\n';
    };
    if (name.empty()) return reject("missing NAME");
    if (model.assembly().findInstance(name)) return reject("duplicate name");
    const std::string partName = rec.option("PART");
    const Part* source = partName.empty() ? nullptr : model.findPart(partName);
    if (rec.hasOption("PART") && (!source || !source->isDefinition()))
        return reject("source *PART '" + partName + "' not found");

    std::vector<double> trans, rotation;
    for (const auto& line : rec.rawLines) {
        auto fields = splitComma(line);
        while (!fields.empty() && fields.back().empty()) fields.pop_back();
        if (fields.empty()) continue;
        const std::size_t width = !trans.empty() || fields.size() > 3 ? 7 : 3;
        if (!rotation.empty() || fields.size() > width)
            return reject("expected optional translation followed by optional rotation");
        std::vector<double> values(width, 0.);
        for (std::size_t i = 0; i < fields.size(); ++i) {
            auto& field = fields[i];
            if (field.empty()) continue;
            std::replace(field.begin(), field.end(), 'D', 'E');
            std::replace(field.begin(), field.end(), 'd', 'e');
            const char* first = field.data();
            const char* last = first + field.size();
            if (*first == '+') ++first;
            const auto parsed = std::from_chars(first, last, values[i]);
            if (parsed.ec != std::errc{} || parsed.ptr != last || !std::isfinite(values[i]))
                return reject("invalid placement value '" + field + "'");
        }
        if (width == 3) {
            trans = std::move(values);
        } else {
            // A、B 是轴线上两点。用原位的 B − A 表示轴方向。
            for (std::size_t i = 0; i < 3; ++i) values[3 + i] -= values[i];
            const double length = std::hypot(values[3], values[4], values[5]);
            if (!std::isfinite(length) || length == 0.0) return reject("invalid rotation axis");
            rotation = std::move(values);
        }
    }

    auto& instance = source ? copyInstanceMesh(model, ctx, *source, name) : model.createInstance(name);
    if (!trans.empty()) instance.setTranslation(trans[0], trans[1], trans[2]);
    if (!rotation.empty()) instance.setRotation(rotation.data(), rotation.data() + 3, rotation[6]);
    ctx.currentInstance = &instance;
    if (!source) ctx.currentPart = instance.part();
    std::cout << "[Assembly] instance '" << name << "'"
              << (source ? " -> part '" + partName + "'" : " (embedded geometry)") << '\n';
}

void Abaqus_Reader::handleEndInstance(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    (void)rec; (void)model;
    if (ctx.currentInstance) ctx.currentInstance->applyPlacement();
    ctx.currentPart = nullptr;
    ctx.currentInstance = nullptr;
}

Step& Abaqus_Reader::getOrCreateCurrentStep(FemModle& model, Context& ctx) {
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
    ctx.currentOutputRequestIndex = -1;
    ctx.awaitingAnalysis = true;
    Step& st = getOrCreateCurrentStep(model, ctx);
    if (rec.hasOption("NLGEOM")) {
        const std::string v = toUpper(rec.option("NLGEOM"));
        st.setNlgeomFromInput(v.empty() || v == "YES");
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
    Step& st = getOrCreateCurrentStep(model, ctx);
    st.setType(Step::Type::Static);
    st.setDefaultNlgeom(false);
    st.setTimePeriod(parseStepPeriod(rec));
}

void Abaqus_Reader::handleDynamic(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = getOrCreateCurrentStep(model, ctx);
    st.setType(rec.hasOption("EXPLICIT") ? Step::Type::ExplicitDynamic : Step::Type::Unknown);
    // Abaqus/Explicit 默认 NLGEOM=YES；显式 *STEP 中的 NLGEOM=NO 保留用户设置。
    if (st.type() == Step::Type::ExplicitDynamic) st.setDefaultNlgeom(true);
    st.setTimePeriod(parseStepPeriod(rec));
    if (st.type() != Step::Type::ExplicitDynamic || rec.rawLines.empty() ||
        rec.hasOption("DIRECT USER CONTROL") || rec.hasOption("FIXED TIME INCREMENTATION")) return;
    const auto fields = splitComma(rec.rawLines.front());
    if (fields.size() > 3 && !trim(fields[3]).empty()) {
        double maxDt = 0.0;
        if (!parseDouble(fields[3], maxDt) || !std::isfinite(maxDt) || maxDt < 0.0)
            throw std::runtime_error("invalid *DYNAMIC, EXPLICIT maximum time increment");
        st.setMaxTimeIncrement(maxDt);
    }
}

void Abaqus_Reader::handleOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = getOrCreateCurrentStep(model, ctx);
    OutputRequest request;
    const bool field = rec.hasOption("FIELD");
    const bool history = rec.hasOption("HISTORY");
    const bool diag = rec.hasOption("DIAGNOSTICS");
    const int modeCount = static_cast<int>(field) + static_cast<int>(history) +
                          static_cast<int>(diag);
    if (modeCount != 1) {
        request.mode = "INVALID";
        std::cerr << "[Abaqus_Reader] WARNING: *OUTPUT requires exactly one of FIELD, HISTORY, or DIAGNOSTICS\n";
    } else if (history) {
        request.mode = "HISTORY";
    } else if (field) {
        request.mode = "FIELD";
    } else {
        request.mode = "DIAGNOSTICS";
    }
    request.options = rec.options;
    const std::string mode = request.mode;
    ctx.currentOutputRequestIndex =
        static_cast<int>(st.addOutputRequest(std::move(request)));
    if (mode == "FIELD" || mode == "HISTORY") st.setOutputMode(mode);

    const std::string freq = rec.hasOption("FREQUENCY") ? rec.option("FREQUENCY") : rec.option("FREQ");
    if (!freq.empty()) {
        int f = 0;
        if (parseInt(freq, f)) st.setOutputFrequency(f);
    }
}

void Abaqus_Reader::handleNodeOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = getOrCreateCurrentStep(model, ctx);
    if (ctx.currentOutputRequestIndex < 0 ||
        static_cast<std::size_t>(ctx.currentOutputRequestIndex) >= st.outputRequests().size()) {
        std::cerr << "[Abaqus_Reader] WARNING: *NODE OUTPUT without a preceding *OUTPUT request\n";
        recordUnknown(rec);
        return;
    }

    // 保留 VARIABLE=PRESELECT/ALL、NSET/SURFACE 等关键字选项及原始变量行。
    st.addOutputVariableRequest(static_cast<std::size_t>(ctx.currentOutputRequestIndex),
                                OutputVariableRequest{rec.name, rec.options, rec.rawLines});
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        for (auto& variable : vars) {
            variable = toUpper(trim(variable));
            // PRESELECT/ALL 是请求模式，不是单个变量名；保持在完整请求记录中。
            if (!variable.empty() && variable != "PRESELECT" && variable != "ALL")
                st.addNodeOutputVars({variable});
        }
    }
}

void Abaqus_Reader::handleElementOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = getOrCreateCurrentStep(model, ctx);
    if (ctx.currentOutputRequestIndex < 0 ||
        static_cast<std::size_t>(ctx.currentOutputRequestIndex) >= st.outputRequests().size()) {
        std::cerr << "[Abaqus_Reader] WARNING: *ELEMENT OUTPUT without a preceding *OUTPUT request\n";
        recordUnknown(rec);
        return;
    }

    // DIRECTIONS、POSITION、ELSET、VARIABLE 等选项与变量数据行一起保留，
    // 供后续结果/VTK 输出层按 Abaqus 语义解释。
    st.addOutputVariableRequest(static_cast<std::size_t>(ctx.currentOutputRequestIndex),
                                OutputVariableRequest{rec.name, rec.options, rec.rawLines});
    const std::string elset = rec.option("ELSET");
    if (!elset.empty()) st.setElementOutputRegion(elset);
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        for (auto& variable : vars) {
            variable = toUpper(trim(variable));
            if (!variable.empty() && variable != "PRESELECT" && variable != "ALL")
                st.addElementOutputVars({variable});
        }
    }
}

void Abaqus_Reader::handleEnergyOutput(const KeywordRecord& rec, FemModle& model, Context& ctx) {
    Step& st = getOrCreateCurrentStep(model, ctx);
    if (ctx.currentOutputRequestIndex < 0 ||
        static_cast<std::size_t>(ctx.currentOutputRequestIndex) >= st.outputRequests().size()) {
        std::cerr << "[Abaqus_Reader] WARNING: *ENERGY OUTPUT without a preceding *OUTPUT request\n";
        recordUnknown(rec);
        return;
    }

    // HISTORY 的 VARIABLE=PRESELECT/ALL 等请求选项也保存在子请求中。
    st.addOutputVariableRequest(static_cast<std::size_t>(ctx.currentOutputRequestIndex),
                                OutputVariableRequest{rec.name, rec.options, rec.rawLines});
    for (const auto& line : rec.rawLines) {
        auto vars = splitComma(line);
        for (auto& variable : vars) {
            variable = toUpper(trim(variable));
            if (!variable.empty() && variable != "PRESELECT" && variable != "ALL")
                st.addEnergyOutputVars({variable});
        }
    }
}

} // namespace DGFEM


