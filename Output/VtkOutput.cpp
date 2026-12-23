#include "VtkOutput.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Node.h"
#include "../Core/Element.h"
#include "../Core/Part.h"
#include "../Core/Step.h"
#include "../Core/Reader_KeyFile.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <utility>

namespace DGFEM {
namespace {

template<class T>
struct Region {
    bool all = false;
    std::unordered_set<const T*> items;

    bool contains(const T* item) const { return all || items.count(item) != 0; }
    bool empty() const { return !all && items.empty(); }
    void add(const std::vector<const T*>& selection) {
        if (!all) items.insert(selection.begin(), selection.end());
    }
};

struct FrameFields {
    std::set<const ContactDomain*> forces, pressures;
    std::map<std::string, Region<Node>> nodes;
    Region<Element> stress;
    Region<Element> allPoints;
    Region<Element> defaultPoints;
    std::map<int, Region<Element>> selectedPoints;
    Region<Element> peeq;
    Region<Element> temp, flux, pe, yields, pener;
    Region<Element> emsf, edt;
};

struct StressValue {
    std::optional<std::array<std::array<double, 3>, 3>> tensor;
    double mises = 0.0;
    std::optional<double> shellZeta; // 单点面内积分壳的截面坐标，供云图分区。
    bool envelope = false;
};

struct CellFields {
    std::vector<StressValue> stress;
    std::vector<std::vector<StressValue>> layers;
    std::vector<std::optional<double>> peeq;
    std::vector<std::optional<double>> temp;
    std::vector<std::optional<std::array<double,3>>> flux;
    std::vector<std::optional<std::array<double,6>>> pe;
    std::vector<std::optional<double>> yields, pener;
    std::vector<std::optional<double>> emsf, edt, rawDt, usedSf, usedDt;
};

struct StressRange {
    double min = std::numeric_limits<double>::infinity();
    double max = -std::numeric_limits<double>::infinity();
    double sum = 0.0;
    std::size_t count = 0;

    void add(double value) {
        min = std::min(min, value);
        max = std::max(max, value);
        sum += value;
        ++count;
    }
};

struct ContourRegion {
    StressRange range;
    std::unordered_map<int, StressRange> nodes;
};

struct ContourLayer {
    std::string suffix;
    const std::vector<StressValue>& stress;
    std::map<const Section*, std::map<std::pair<bool, double>, ContourRegion>> regions;
};

std::string option(const std::map<std::string, std::string>& opts, const char* key) {
    const auto it = opts.find(key);
    return it == opts.end() ? "" : it->second;
}

std::set<std::string> variables(const OutputVariableRequest& sub) {
    std::set<std::string> vars;
    for (const std::string& line : sub.dataLines) {
        for (const std::string& field : Reader_KeyFile::splitComma(line)) {
            const std::string val = Reader_KeyFile::toUpper(Reader_KeyFile::trim(field));
            if (!val.empty()) vars.insert(val);
        }
    }
    const std::string preset = Reader_KeyFile::toUpper(option(sub.options, "VARIABLE"));
    if (preset == "PRESELECT" || preset == "ALL") {
        if (sub.keyword == "NODE OUTPUT") {
            vars.insert("U");
            if (preset == "ALL") vars.insert({"V", "A"});
        }
        if (sub.keyword == "ELEMENT OUTPUT") vars.insert({"S", "PEEQ"});
    }
    return vars;
}

std::vector<int> sectionPoints(const OutputVariableRequest& sub) {
    if (sub.dataLines.empty() || sub.options.count("ALLSECTIONPTS")) return {};

    std::vector<int> points;
    for (const std::string& field : Reader_KeyFile::splitComma(sub.dataLines.front())) {
        const std::string token = Reader_KeyFile::trim(field);
        if (token.empty()) continue;
        int number = 0;
        const char* end = token.data() + token.size();
        const auto parsed = std::from_chars(token.data(), end, number);
        // 变量名出现在首行时，表示省略了可选的截面点数据行。
        if (parsed.ec != std::errc{} || parsed.ptr != end) return {};
        if (number <= 0) throw std::runtime_error("section point numbers must be positive");
        points.push_back(number);
    }
    return points;
}

// 刚体参考点的转动量随对应的平动量一起输出，温度统一使用 DOF 11。
void selectNodes(FrameFields& fields, std::set<std::string> vars,
                 const std::string& nset, const FemModle& model, const Step& step) {
    const bool heat = step.heat().explicitTD;
    const bool rigid = heat && !model.bodies().empty();
    if (heat && vars.erase("NT")) vars.insert("NT11");
    if (heat && vars.erase("RFL11")) vars.insert("RFL");
    if (rigid) {
        if (vars.count("U")) vars.insert("UR");
        if (vars.count("V")) vars.insert("VR");
        if (vars.count("A")) vars.insert("AR");
        if (vars.count("RF")) vars.insert("RM");
    }
    std::vector<const Node*> nodes;
    if (!nset.empty()) nodes = model.resolveNodeTarget(nset, &step);
    for (const auto& name : vars) {
        const bool trans = name == "U" || name == "V" || name == "A";
        const bool thermal = heat && (name == "NT11" || name == "RFL" || name == "RF" ||
                                      name == "QFRIC" || name == "QFILM" || name == "MASS");
        const bool rot = rigid && (name == "UR" || name == "VR" || name == "AR" || name == "RM");
        if (!trans && !thermal && !rot) continue;
        auto& reg = fields.nodes[name];
        if (nset.empty()) reg.all = true;
        else reg.add(nodes);
    }
}

FrameFields frameFields(const FemModle& model, const OutputFrame& frame) {
    FrameFields fields;
    const bool heat = frame.step.heat().explicitTD;
    // 按命中的请求合并变量和区域。含 NSET/ELSET 时沿模型的装配命名空间解析。
    for (const OutputRequest* req : frame.requests) {
        const std::string preset = Reader_KeyFile::toUpper(option(req->options, "VARIABLE"));
        if (preset == "PRESELECT" || preset == "ALL" ||
            (preset.empty() && req->variables.empty())) {
            std::set<std::string> vars{"U"};
            if (heat) vars.insert("NT11");
            fields.stress.all = true;
            fields.defaultPoints.all = true;
            fields.peeq.all = true;
            if (preset == "ALL") {
                vars.insert({"V","A"});
                if (heat) {
                    vars.insert({"RF","RFL","MASS"});
                    fields.emsf.all = fields.edt.all = true;
                    fields.temp.all = fields.flux.all = true;
                    fields.pe.all = fields.yields.all = fields.pener.all = true;
                }
                fields.allPoints.all = true;
            }
            selectNodes(fields,vars,"",model,frame.step);
        }
        for (const OutputVariableRequest& sub : req->variables) {
            auto vars = variables(sub);
            const auto mode = Reader_KeyFile::toUpper(option(sub.options, "VARIABLE"));
            if (heat && (mode == "ALL" || mode == "PRESELECT")) {
                if (sub.keyword == "NODE OUTPUT") {
                    vars.insert("NT11");
                    if (mode == "ALL") vars.insert({"RF","RFL","MASS"});
                }
                if (mode == "ALL" && sub.keyword == "ELEMENT OUTPUT")
                    vars.insert({"TEMP","HFL","PE","YIELDS","PENER","EMSF","EDT"});
            }
            if (sub.keyword == "CONTACT OUTPUT" && model.contact().active()) {
                const auto set = option(sub.options,"CPSET");
                for (const auto* domain : model.contact().select(set)) {
                    if (vars.count("CFORCE")) fields.forces.insert(domain);
                    if (vars.count("CSTRESS")) fields.pressures.insert(domain);
                }
            } else if (sub.keyword == "NODE OUTPUT") {
                if (sub.options.count("SURFACE")) continue;
                const std::string nset = option(sub.options, "NSET");
                selectNodes(fields,vars,nset,model,frame.step);
            } else if (sub.keyword == "ELEMENT OUTPUT") {
                std::vector<Region<Element>*> selected;
                if (heat) {
                    if (vars.count("TEMP")) selected.push_back(&fields.temp);
                    if (vars.count("HFL")) selected.push_back(&fields.flux);
                    if (vars.count("PE")) selected.push_back(&fields.pe);
                    if (vars.count("YIELDS")) selected.push_back(&fields.yields);
                    if (vars.count("PENER")) selected.push_back(&fields.pener);
                    if (vars.count("EMSF")) selected.push_back(&fields.emsf);
                    if (vars.count("EDT")) selected.push_back(&fields.edt);
                }
                if (vars.count("PEEQ")) selected.push_back(&fields.peeq);
                if (selected.empty() && !vars.count("S")) continue;
                const std::string elset = option(sub.options, "ELSET");
                std::vector<const Element*> elems;
                if (!elset.empty()) elems = model.resolveElementTarget(elset, &frame.step);
                for (auto* region : selected) {
                    if (elset.empty()) region->all = true;
                    else region->add(elems);
                }
                if (vars.count("S")) {
                    if (elset.empty()) fields.stress.all = true;
                    else fields.stress.add(elems);
                    if (sub.options.count("ALLSECTIONPTS")) {
                        if (elset.empty()) fields.allPoints.all = true;
                        else fields.allPoints.add(elems);
                    } else {
                        const auto points = sectionPoints(sub);
                        if (points.empty()) {
                            if (elset.empty()) fields.defaultPoints.all = true;
                            else fields.defaultPoints.add(elems);
                        }
                        for (int point : points) {
                            auto& region = fields.selectedPoints[point];
                            if (elset.empty()) region.all = true;
                            else region.add(elems);
                        }
                    }
                }
            }
        }
    }
    return fields;
}

void writeTime(std::ostream& out, const FemModle& model, const OutputFrame& frame, const FrameFields& fields) {
    auto domains = fields.forces;
    domains.insert(fields.pressures.begin(),fields.pressures.end());
    const bool thermal = frame.step.heat().explicitTD;
    const int count = (domains.empty() ? 6 : (thermal ? 9 : 7)) + (thermal ? 11 : 0);
    out << "FIELD FieldData " << count << "\n"
        << "TimeValue 1 1 double\n" << frame.time.analysisTime() << '\n'
        << "StepTime 1 1 double\n" << frame.time.currentTime() << '\n'
        << "Increment 1 1 int\n" << frame.time.stepCount() << '\n'
        << "Frame 1 1 unsigned_long\n" << frame.index << '\n'
        << "Step 1 1 unsigned_long\n" << frame.stepNo << '\n'
        << "StepFrame 1 1 unsigned_long\n" << frame.stepFrame << '\n';
    if (thermal) {
        const auto& ms = model.scaling();
        const auto& dp = ms.momentum();
        out << "DMASS 1 1 double\n" << ms.massChange() << '\n'
            << "MASS_ADDED 1 1 double\n" << ms.addedMass() << '\n'
            << "MS_WORK 1 1 double\n" << ms.massWork() << '\n'
            << "MS_KE0 1 1 double\n" << ms.initialKE() << '\n'
            << "MS_IMPULSE 3 1 double\n" << dp[0] << ' ' << dp[1] << ' ' << dp[2] << '\n'
            << "MS_UPDATES 1 1 int\n" << ms.updates() << '\n'
            << "ALLKE 1 1 double\n" << model.kineticEnergy() << '\n'
            << "DT 1 1 double\n" << frame.time.usedDt() << '\n'
            << "DT_MECH 1 1 double\n" << ms.mechDt() << '\n'
            << "DT_CONTACT 1 1 double\n" << ms.contactDt() << '\n'
            << "DT_THERMAL 1 1 double\n" << (std::isfinite(ms.heatDt()) ? ms.heatDt() : 0.) << '\n';
    }
    if (!domains.empty()) {
        double loss = 0., heat = 0., adjust = 0.;
        for (const auto* domain : domains) {
            loss += domain->work();
            heat += domain->heatWork();
            adjust += domain->heatAdjust();
        }
        out << "CFRICWORK 1 1 double\n" << loss << '\n';
        if (thermal) out << "CFRICHEAT 1 1 double\n" << heat << '\n';
        if (thermal) out << "CFRICADJ 1 1 double\n" << adjust << '\n';
    }
}

void writeShear(std::ostream& out, const std::vector<const Node*>& nodes,
                const std::set<const ContactDomain*>& domains, bool stress,
                const std::string& suffix = {}) {
    // VALID 表示节点属于所选接触面，尚未闭合时也有有效的零压力。
    out << "SCALARS " << (stress ? "CSTRESS_VALID" : "CFORCE_VALID")
        << suffix << " int 1\nLOOKUP_TABLE default\n";
    for (const Node* node : nodes) {
        bool valid = false;
        for (const auto* domain : domains) {
            if (!domain->contains(node)) continue;
            valid = true;
            break;
        }
        out << valid << '\n';
    }
    out << "VECTORS " << (stress ? "CSHEAR" : "CSHEARF") << suffix << " double\n";
    // 同一接触对的正反向搜索共用合力投影面积。不同接触对须先各自换算应力。
    std::map<std::size_t,std::vector<const ContactDomain*>> pairs;
    for (const auto* domain : domains) pairs[domain->pairNo()].push_back(domain);
    for (const Node* node : nodes) {
        std::array<double,3> sum{};
        for (const auto& item : pairs) {
            const auto& pair = item.second;
            const bool project = stress && pair.front()->projected();
            std::array<double,3> shear{};
            for (const auto* domain : pair) {
                const auto value = domain->shear(node,stress && !project);
                for (int j=0; j<3; ++j) shear[j] += value[j];
            }
            const double area = project ? pair.front()->shearArea(node,shear) : 1.;
            if (area>0.)
                for (int j=0; j<3; ++j) sum[j] += shear[j]/area;
        }
        out << sum[0] << ' ' << sum[1] << ' ' << sum[2] << '\n';
    }
}

double pairPressure(const std::set<const ContactDomain*>& pair, const Node* node) {
    const auto* first = *pair.begin();
    if (!first->projected()) {
        double sum = 0.;
        for (const auto* domain : pair) sum += domain->pressure(node);
        return sum;
    }
    std::array<double,3> force{};
    for (const auto* domain : pair) {
        const auto f = domain->force(node);
        for (int j=0; j<3; ++j) force[j] += f[j];
    }
    return first->pressure(node,force);
}

// 多接触对保留合成场。另按输入中接触对的数据行序号输出，避免共享节点上的峰值互相抵消。
void writePressure(std::ostream& out, const std::vector<const Node*>& nodes,
                   const std::set<const ContactDomain*>& domains) {
    std::map<std::size_t,std::set<const ContactDomain*>> pairs;
    for (const auto* domain : domains) pairs[domain->pairNo()].insert(domain);
    std::vector<double> sum(nodes.size(),0.);
    for (const auto& [id,pair] : pairs) {
        const std::string suffix = "_PAIR_"+std::to_string(id);
        if (pairs.size()>1) out << "SCALARS CPRESS" << suffix << " double 1\nLOOKUP_TABLE default\n";
        for (std::size_t i=0; i<sum.size(); ++i) {
            const double p = pairPressure(pair,nodes[i]);
            sum[i] += p;
            if (pairs.size()>1) out << p << '\n';
        }
        if (pairs.size()>1) writeShear(out,nodes,pair,true,suffix);
    }
    out << "SCALARS CPRESS double 1\nLOOKUP_TABLE default\n";
    for (double p : sum) out << p << '\n';
    writeShear(out,nodes,domains,true);
}

double reaction(const FemModle& model, const Node& node, int comp) {
    // 参考点采用刚体方程已求出的场输出反力，不能再叠加从属节点的惯性力。
    if (node.rigidRef()) return node.rigid()->fieldRF()[comp];
    const int eq = node.solveDof(comp);
    if (eq <= 0 || !model.nodeBC(eq-1)) return 0.;
    return node.dofMass(comp)*node.dofAccel(comp) - node.dofForce(comp);
}

void writePoints(std::ostream& out, const FemModle& model, const std::vector<const Node*>& nodes,
                 const FrameFields& fields) {
    std::unordered_map<int,const HeatSlot*> slots;
    if (fields.nodes.count("RFL") || fields.nodes.count("QFRIC") || fields.nodes.count("QFILM")) {
        slots.reserve(model.heatSlots().size());
        for (const auto& slot : model.heatSlots()) slots.emplace(slot.nodeId,&slot);
    }
    for (const auto& item : fields.nodes) {
        const auto& name = item.first;
        const auto& reg = item.second;
        const bool scalar = name == "NT11" || name == "RFL" || name=="QFRIC" || name=="QFILM" || name=="MASS";
        const bool rot = name == "UR" || name == "VR" || name == "AR" || name == "RM";
        const bool force = name == "RF" || name == "RM";
        const int first = rot ? Node::kNDofTrans : 0;
        double (Node::*value)(int) const = &Node::dof;
        if (name == "V" || name == "VR") value = &Node::dofVel;
        else if (name == "A" || name == "AR") value = &Node::dofAccel;
        if (scalar) out << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
        else out << "VECTORS " << name << " double\n";
        std::vector<bool> valid;
        valid.reserve(nodes.size());
        bool mask = !reg.all;
        for (const Node* node : nodes) {
            // 从属节点有运动和独立的温度，机械反力与转动归参考点。
            bool ok = reg.contains(node);
            if (scalar) ok = ok && node->solveDof(Node::kDofTemperature)>0;
            const HeatSlot* slot = nullptr;
            if (name=="MASS") ok = ok && !node->rigid() && node->dofMass(0)>0.;
            if (ok && scalar && name!="NT11" && name!="MASS") {
                slot = slots.at(node->getId());
                if (name=="QFILM") ok = slot->onFilm;
                if (name=="QFRIC") ok = slot->onFric;
            }
            if (rot || (force && node->rigid())) ok = ok && node->rigidRef();
            valid.push_back(ok);
            mask = mask || !ok;
            if (!ok) out << (scalar ? "0\n" : "0 0 0\n");
            else if (scalar) {
                double val = node->temp();
                if (name=="MASS") val = node->dofMass(0);
                if (name=="RFL") val = slot->reaction;
                if (name=="QFRIC") val = slot->fricRate;
                if (name=="QFILM") val = slot->film;
                out << val << '\n';
            }
            else {
                for (int k=first; k<first+3; ++k) {
                    const double val = force ? reaction(model,*node,k) : (node->*value)(k);
                    out << val << (k == first+2 ? '\n' : ' ');
                }
            }
        }
        if (mask) {
            out << "SCALARS " << name << "_VALID int 1\nLOOKUP_TABLE default\n";
            for (bool ok : valid) out << ok << '\n';
        }
    }
}

double vonMises(const std::array<std::array<double, 3>, 3>& s) {
    const double d01 = s[0][0] - s[1][1];
    const double d12 = s[1][1] - s[2][2];
    const double d20 = s[2][2] - s[0][0];
    return std::sqrt(0.5 * (d01*d01 + d12*d12 + d20*d20) +
                     3.0 * (s[0][1]*s[0][1] + s[1][2]*s[1][2] + s[2][0]*s[2][0]));
}

void writeStress(std::ostream& out, const std::string& suffix,
                 const std::vector<StressValue>& values) {
    out << "TENSORS S" << suffix << " double\n";
    for (const StressValue& val : values) {
        if (!val.tensor) out << "0 0 0\n0 0 0\n0 0 0\n";
        else for (const auto& row : *val.tensor)
            out << row[0] << ' ' << row[1] << ' ' << row[2] << '\n';
    }
    out << "SCALARS S_MISES" << suffix << " double 1\nLOOKUP_TABLE default\n";
    for (const StressValue& val : values) out << val.mises << '\n';
    bool missing = false;
    for (const StressValue& val : values) missing = missing || !val.tensor;
    if (missing) {
        out << "SCALARS S_VALID" << suffix << " int 1\nLOOKUP_TABLE default\n";
        for (const StressValue& val : values) out << val.tensor.has_value() << '\n';
    }
}

bool hasCentroidStress(const Element& elem) {
    const auto& type = elem.type();
    return type == "S4R" || type == "S4" || type == "S3" || type == "S3R";
}

// 当前热力实体每单元一个材料点，通过虚函数查询。缺少该物理量时不写伪零值。
template<class T>
void collectPoint(const std::vector<const Element*>& elems, const Region<Element>& region,
                  std::optional<T> (MaterialPointState::*read)() const,
                  std::vector<std::optional<T>>& values) {
    if (region.empty()) return;
    for (std::size_t i=0; i<elems.size(); ++i) {
        const Element* elem = elems[i];
        if (!region.contains(elem) || elem->rigid() || !elem->hasHeat()) continue;
        if (elem->numIntegrationPoints()!=1)
            throw std::runtime_error("thermal plastic field requires a single material point");
        const auto val = (elem->integrationPoint(0)->*read)();
        if (!val) continue;
        if (values.empty()) values.resize(elems.size());
        values[i] = val;
    }
}

CellFields collectCells(const std::vector<const Element*>& elems, const FrameFields& fields,
                        const MassScaleManager& ms) {
    CellFields data;
    if (!fields.emsf.empty()) {
        data.emsf.resize(elems.size());
        data.usedSf.resize(elems.size());
    }
    if (!fields.edt.empty()) {
        data.edt.resize(elems.size());
        data.usedDt.resize(elems.size());
        data.rawDt.resize(elems.size());
    }
    if (!data.emsf.empty() || !data.edt.empty()) {
        for (std::size_t i=0; i<elems.size(); ++i) {
            const auto* el = elems[i];
            if (el->rigid() || !el->hasHeat()) continue;
            if (fields.emsf.contains(el)) {
                data.emsf[i] = el->massScale();
                data.usedSf[i] = ms.usedScale(*el);
            }
            if (fields.edt.contains(el)) {
                data.edt[i] = el->coupledDt();
                data.usedDt[i] = ms.usedDt(*el);
                data.rawDt[i] = el->elementDt()/std::sqrt(el->massScale());
            }
        }
    }
    collectPoint(elems,fields.pe,&MaterialPointState::plasticStrain,data.pe);
    collectPoint(elems,fields.yields,&MaterialPointState::yieldStress,data.yields);
    collectPoint(elems,fields.pener,&MaterialPointState::plasticEnergy,data.pener);
    const bool temp = !fields.temp.empty();
    const bool flux = !fields.flux.empty();
    if (temp) data.temp.resize(elems.size());
    if (flux) data.flux.resize(elems.size());
    // 热传导对刚体依然有效。只读取当前构形下的单元热量，不重新装配或推进历史。
    if (temp || flux) {
        for (std::size_t i=0; i<elems.size(); ++i) {
            const Element* elem = elems[i];
            const bool getT = fields.temp.contains(elem);
            const bool getQ = fields.flux.contains(elem);
            if ((!getT && !getQ) || !elem->hasHeat()) continue;
            const auto terms = elem->heatTerms();
            if (getT) data.temp[i] = terms.temp;
            if (getQ) data.flux[i] = terms.flux;
        }
    }
    const bool needPeeq = !fields.peeq.empty();
    if (fields.stress.empty() && !needPeeq) return data;
    auto& primary = data.stress;
    auto& layers = data.layers;
    auto& peeq = data.peeq;
    primary.resize(elems.size());
    if (needPeeq) peeq.resize(elems.size());
    bool hasStress = false;
    bool hasPeeq = false;
    for (std::size_t i = 0; i < elems.size(); ++i) {
        const Element* elem = elems[i];
        if (elem->rigid()) continue;
        if (needPeeq) {
            if (fields.peeq.contains(elem)) {
                for (const MaterialPointState* point : elem->integrationPoints()) {
                    const auto val = point->equivalentPlasticStrain();
                    if (val && (!peeq[i] || *val > *peeq[i])) peeq[i] = val;
                }
            }
            hasPeeq = hasPeeq || peeq[i].has_value();
        }
        if (!fields.stress.contains(elem)) continue;
        const int nPoints = elem->numIntegrationPoints();
        const bool shell = elem->category() == Element::Category::Shell;
        const bool allPts = fields.allPoints.contains(elem);
        const bool usePeak = !shell || fields.defaultPoints.contains(elem);
        double bottom = std::numeric_limits<double>::infinity();
        for (int g = 0; g < nPoints; ++g) {
            const auto point = fields.selectedPoints.find(g + 1);
            const bool chosen = allPts || (shell && point != fields.selectedPoints.end() &&
                                           point->second.contains(elem));
            if (shell && !usePeak && !chosen) continue;
            StressValue val;
            val.tensor = elem->globalStress(g);
            if (!val.tensor) continue;
            hasStress = true;
            val.mises = vonMises(*val.tensor);
            // 默认取最大 Mises，S 保留同一积分点的张量。指定截面点时保留原选择顺序。
            if (shell) {
                const double zeta = elem->integrationPoint(g)->naturalCoords()[2];
                if (hasCentroidStress(*elem) && std::isfinite(zeta) && std::isfinite(val.mises))
                    val.shellZeta = zeta;
                if (!usePeak && zeta < bottom) {
                    bottom = zeta;
                    primary[i] = val;
                }
            }
            if (usePeak && (!primary[i].tensor || val.mises > primary[i].mises)) {
                primary[i] = val;
                primary[i].envelope = shell;
            }
            if (chosen) {
                const auto index = static_cast<std::size_t>(g);
                if (layers.size() <= index) layers.resize(index + 1);
                if (layers[index].empty()) layers[index].resize(elems.size());
                layers[index][i] = val;
            }
        }
    }
    if (!hasStress) primary.clear();
    if (!hasPeeq) peeq.clear();
    return data;
}

template<class T>
void writeValid(std::ostream& out, const char* name, const std::vector<std::optional<T>>& values) {
    if (std::find(values.begin(),values.end(),std::nullopt) == values.end()) return;
    out << "SCALARS " << name << "_VALID int 1\nLOOKUP_TABLE default\n";
    for (const auto& val : values) out << val.has_value() << '\n';
}

void writeScalar(std::ostream& out, const char* name, const std::vector<std::optional<double>>& values) {
    if (values.empty()) return;
    out << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
    for (const auto& val : values) out << val.value_or(0.) << '\n';
    writeValid(out,name,values);
}

void writeCells(std::ostream& out, const std::vector<const Element*>& elems,
                const CellFields& data, bool adaptive) {
    if (elems.empty() || (!adaptive && data.stress.empty() && data.peeq.empty() &&
                          data.temp.empty() && data.flux.empty() && data.pe.empty() &&
                          data.yields.empty() && data.pener.empty() &&
                          data.emsf.empty() && data.edt.empty())) return;
    out << "CELL_DATA " << elems.size() << '\n';
    // 与 CELLS 共用活动单元顺序，节点平滑不改变层级。
    if (adaptive) {
        out << "SCALARS LEVEL int 1\nLOOKUP_TABLE default\n";
        for (const Element* elem : elems) out << elem->level() << '\n';
        out << "SCALARS GLOBAL_ELEMENT_ID unsigned_long 1\nLOOKUP_TABLE default\n";
        for (const Element* elem : elems) out << elem->globalElementId() << '\n';
        // 每个活动单元直接写一组三通道颜色，跨帧固定为蓝、绿、橙、红。
        // VTK ASCII 的 COLOR_SCALARS 使用 [0, 1]，层级不参与节点外推或平均。
        static constexpr const char* colors[] = {
            "0.16 0.42 0.82\n", "0.08 0.70 0.48\n",
            "1.00 0.68 0.10\n", "0.86 0.15 0.18\n"
        };
        out << "COLOR_SCALARS LEVEL_RGB 3\n";
        for (const Element* elem : elems) {
            const auto level = static_cast<std::size_t>(elem->level());
            // 超出首版 0–3 级的扩展层级用灰色，具体等级仍由 LEVEL 记录。
            out << (level < std::size(colors) ? colors[level] : "0.5 0.5 0.5\n");
        }
    }
    if (!data.stress.empty()) writeStress(out, "", data.stress);
    for (std::size_t i = 0; i < data.layers.size(); ++i)
        if (!data.layers[i].empty()) writeStress(out, "_SP" + std::to_string(i + 1), data.layers[i]);
    writeScalar(out,"PEEQ",data.peeq);
    writeScalar(out,"EMSF",data.emsf);
    writeScalar(out,"EDT",data.edt);
    writeScalar(out,"EDT_RAW",data.rawDt);
    writeScalar(out,"EMSF_INC",data.usedSf);
    writeScalar(out,"EDT_INC",data.usedDt);
    writeScalar(out,"TEMP",data.temp);
    writeScalar(out,"YIELDS",data.yields);
    writeScalar(out,"PENER",data.pener);
    if (!data.pe.empty()) {
        // VTK TENSORS 使用张量剪应变，材料点历史采用工程剪应变。
        out << "TENSORS PE double\n";
        for (const auto& val : data.pe) {
            if (!val) {
                out << "0 0 0\n0 0 0\n0 0 0\n";
                continue;
            }
            const auto& p = *val;
            out << p[0] << ' ' << .5*p[3] << ' ' << .5*p[4] << '\n'
                << .5*p[3] << ' ' << p[1] << ' ' << .5*p[5] << '\n'
                << .5*p[4] << ' ' << .5*p[5] << ' ' << p[2] << '\n';
        }
        writeValid(out,"PE",data.pe);
    }
    if (!data.flux.empty()) {
        out << "VECTORS HFL double\n";
        for (const auto& val : data.flux) {
            if (!val) out << "0 0 0\n";
            else out << (*val)[0] << ' ' << (*val)[1] << ' ' << (*val)[2] << '\n';
        }
        writeValid(out,"HFL",data.flux);
    }
}

void addContourLayer(std::vector<ContourLayer>& layers, const std::string& suffix,
                     const std::vector<StressValue>& stress, const std::vector<const Element*>& elems) {
    if (stress.empty()) return;
    ContourLayer layer{suffix, stress, {}};
    for (std::size_t i = 0; i < elems.size(); ++i) {
        const auto& val = stress[i];
        if (!val.shellZeta) continue;
        const Element& elem = *elems[i];
        // 包络先按单元取峰值，再对所选峰值做节点平均，峰值所在层可随单元变化。
        const auto key = std::make_pair(val.envelope, val.envelope ? 0.0 : *val.shellZeta);
        auto& reg = layer.regions[elem.section()][key];
        reg.range.add(val.mises);
        // 单点面内积分在同一截面点向每个局部节点作常值外推。
        for (int id : elem.nodeIds()) reg.nodes[id].add(val.mises);
    }
    if (!layer.regions.empty()) layers.push_back(std::move(layer));
}

std::optional<double> contourValue(const ContourLayer& layer, const Element& elem,
                                   std::size_t cell, int id) {
    const auto& val = layer.stress[cell];
    if (!val.shellZeta) return std::nullopt;
    const auto key = std::make_pair(val.envelope, val.envelope ? 0.0 : *val.shellZeta);
    const auto& reg = layer.regions.at(elem.section()).at(key);
    const auto& node = reg.nodes.at(id);
    constexpr double threshold = 0.75;
    const double spread = node.max - node.min;
    if (spread == 0.0 || spread < threshold * (reg.range.max - reg.range.min))
        return node.sum / static_cast<double>(node.count);
    return val.mises;
}

using ContourValues = std::vector<std::optional<double>>;

std::vector<ContourValues> buildContourPoints(
    const std::vector<ContourLayer>& layers, const std::vector<const Element*>& elems,
    std::vector<const Node*>& nodes, const std::map<int, int>& vtkIndex,
    std::vector<std::vector<int>>& cells) {
    std::vector<ContourValues> values(nodes.size());
    std::vector<std::map<ContourValues, int>> splits(nodes.size());
    for (std::size_t i = 0; i < elems.size(); ++i) {
        const Element& elem = *elems[i];
        auto& conn = cells.emplace_back();
        conn.reserve(elem.nodeIds().size());
        for (int id : elem.nodeIds()) {
            const int original = vtkIndex.at(id);
            auto& points = splits[original];
            ContourValues corner;
            corner.reserve(layers.size());
            for (const auto& layer : layers) corner.push_back(contourValue(layer, elem, i, id));
            const int index = points.empty() ? original : static_cast<int>(nodes.size());
            const auto result = points.try_emplace(corner, index);
            if (result.second) {
                if (index == original) {
                    values[original] = std::move(corner);
                } else {
                    // VTK 点只有一个值。断点用同坐标副本保留各面的未平均值。
                    const Node* node = nodes[original];
                    nodes.push_back(node);
                    values.push_back(std::move(corner));
                }
            }
            conn.push_back(result.first->second);
        }
    }
    return values;
}

void writeContours(std::ostream& out, const std::vector<ContourLayer>& layers,
                   const std::vector<ContourValues>& values) {
    for (std::size_t i = 0; i < layers.size(); ++i) {
        const auto& suffix = layers[i].suffix;
        const std::string name = suffix.empty() ? "S_MISES" : "S_MISES_NODAL" + suffix;
        out << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
        bool missing = false;
        for (const auto& point : values) {
            const auto val = point.empty() ? std::nullopt : point[i];
            out << val.value_or(0.0) << '\n';
            missing = missing || !val.has_value();
        }
        if (missing) {
            out << "SCALARS " << name << "_POINT_VALID int 1\nLOOKUP_TABLE default\n";
            for (const auto& point : values) out << (!point.empty() && point[i].has_value()) << '\n';
        }
    }
}

bool writeGrid(const std::filesystem::path& path, const FemModle& model, const OutputFrame* frame) {
    FrameFields fields;
    if (frame) fields = frameFields(model, *frame);
    std::error_code ec;
    if (!path.parent_path().empty()) std::filesystem::create_directories(path.parent_path(), ec);

    // Open the target file for the legacy VTK writer below.
    std::ofstream out(path);
    if (!out) {
        std::cerr << "[VtkOutput] cannot open file: " << path << "\n";
        return false;
    }
    out.imbue(std::locale::classic());
    // 初始网格和结果帧采用相同的坐标精度，便于逐节点比对。
    out << std::setprecision(std::numeric_limits<double>::max_digits10);

    const auto& nodes = model.nodes();
    const auto& elements = model.elements();
    const auto& assembly = model.assembly();
    const bool asmOut = !frame && (!assembly.name().empty() || !assembly.instances().empty() ||
                                  assembly.geometryPart());
    // 记录输出节点是否直属于 Assembly。
    std::vector<bool> asmNodes;
    if (asmOut) {
        asmNodes.resize(nodes.size());
        for (const Part* part : model.parts()) {
            if (!part || (!part->instance() && part != assembly.geometryPart())) continue;
            for (const Node* node : part->nodes()) {
                const int index = model.localIdOf(node->getId());
                if (index >= 0) asmNodes[static_cast<std::size_t>(index)] = true;
            }
        }
    }
    std::vector<const Node*> validNodes;
    validNodes.reserve(nodes.size());
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const Node* node = nodes[i];
        if (!node || !node->meshActive() || (asmOut && !asmNodes[i])) continue;
        validNodes.push_back(node);
    }
    const int nNodes = static_cast<int>(validNodes.size());

    // Map model node IDs to dense VTK indices.
    std::map<int, int> vtkIndex;
    for (int i = 0; i < nNodes; ++i)
        vtkIndex[validNodes[static_cast<size_t>(i)]->getId()] = i;

    std::vector<const Element*> validElems;
    validElems.reserve(elements.size());
    for (const Element* element : elements) {
        if (!element || !element->meshActive() || !element->topologyBound() ||
            element->vtkType() < 0) continue;
        const Part* part = element->part();
        if (asmOut && (!part || (!part->instance() && part != assembly.geometryPart()))) continue;
        bool valid = true;
        for (int nodeId : element->nodeIds()) {
            if (vtkIndex.find(nodeId) == vtkIndex.end()) {
                valid = false;
                break;
            }
        }
        if (valid) validElems.push_back(element);
    }

    const auto data = frame ? collectCells(validElems, fields, model.scaling()) : CellFields{};
    std::vector<ContourLayer> layers;
    addContourLayer(layers, "", data.stress, validElems);
    for (std::size_t i = 0; i < data.layers.size(); ++i)
        addContourLayer(layers, "_SP" + std::to_string(i + 1), data.layers[i], validElems);
    std::vector<std::vector<int>> cells;
    std::vector<ContourValues> contours;
    if (!layers.empty()) contours = buildContourPoints(layers, validElems, validNodes, vtkIndex, cells);

    // ---- VTK header ----
    out << "# vtk DataFile Version 3.0\n";
    out << "DGFEM output - " << model.name() << "\n";
    out << "ASCII\n";
    out << "DATASET UNSTRUCTURED_GRID\n";
    if (frame) writeTime(out, model, *frame, fields);

    // 初始网格写参考坐标，计算帧写当前坐标。
    out << "POINTS " << validNodes.size() << " double\n";
    for (const Node* n : validNodes) {
        if (frame) out << n->x() + n->dof(0) << ' ' << n->y() + n->dof(1) << ' ' << n->z() + n->dof(2) << '\n';
        else out << n->x() << ' ' << n->y() << ' ' << n->z() << '\n';
    }

    // ---- CELLS: element connectivity (counts + mapped point indices) ----
    size_t totalCells = validElems.size();
    size_t totalInts = 0;
    for (const Element* e : validElems)
        totalInts += 1 + static_cast<size_t>(e->numNodes());

    out << "CELLS " << totalCells << " " << totalInts << "\n";
    for (std::size_t i = 0; i < totalCells; ++i) {
        const Element* e = validElems[i];
        out << e->numNodes();
        if (cells.empty()) {
            for (int id : e->nodeIds()) out << ' ' << vtkIndex.at(id);
        } else {
            for (int index : cells[i]) out << ' ' << index;
        }
        out << "\n";
    }

    // ---- CELL_TYPES: polymorphic per-element VTK cell type ----
    out << "CELL_TYPES " << totalCells << "\n";
    for (const Element* e : validElems) out << e->vtkType() << "\n";

    if (frame) {
        if (!validNodes.empty() && (!fields.nodes.empty() || !layers.empty() || !fields.forces.empty() || !fields.pressures.empty())) {
            out << "POINT_DATA " << validNodes.size() << '\n';
            writePoints(out, model, validNodes, fields);
            if (frame->step.heat().explicitTD || !fields.forces.empty() || !fields.pressures.empty()) {
                // 应力不连续处会复制绘图点，汇总接触力时按模型节点号去重。
                out << "SCALARS ModelNodeId int 1\nLOOKUP_TABLE default\n";
                for (const Node* node : validNodes) out << node->getId() << '\n';
            }
            if (frame->step.heat().explicitTD) {
                out << "SCALARS ExternalNodeId int 1\nLOOKUP_TABLE default\n";
                for (const Node* node : validNodes) out << node->externalId() << '\n';
                if (!model.bodies().empty()) {
                    out << "SCALARS RigidReference int 1\nLOOKUP_TABLE default\n";
                    for (const Node* node : validNodes) out << node->rigidRef() << '\n';
                }
            }
            if (!fields.forces.empty()) {
                out << "VECTORS CNORMF double\n";
                for (const Node* node : validNodes) {
                    std::array<double,3> f{};
                    for (const auto* domain : fields.forces) {
                        const auto value = domain->force(node);
                        for (int j=0; j<3; ++j) f[j] += value[j];
                    }
                    out << f[0] << ' ' << f[1] << ' ' << f[2] << '\n';
                }
                writeShear(out,validNodes,fields.forces,false);
            }
            if (!fields.pressures.empty()) writePressure(out,validNodes,fields.pressures);
            writeContours(out, layers, contours);
        }
    }
    writeCells(out, validElems, data, !model.adaptCfg().empty());
    out.close();
    if (!out) std::cerr << "[VtkOutput] could not finish writing: " << path << '\n';
    return static_cast<bool>(out);
}

} // namespace

bool VtkOutput::writeInitialMesh(const FemModle& model, const std::string& fileName) const {
    return writeGrid(std::filesystem::path(outputDir_) / fileName, model, nullptr);
}

bool VtkOutput::writeFrame(const FemModle& model, const OutputFrame& frame) const {
    std::filesystem::path file = model.inputFilePath().stem();
    if (file.empty()) file = "model";
    file += "_step" + std::to_string(frame.stepNo) + "_" + std::to_string(frame.stepFrame) + ".vtk";
    return writeGrid(std::filesystem::path(outputDir_) / file, model, &frame);
}

} // namespace DGFEM


