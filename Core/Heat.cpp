#include "Material.h"
#include "Node.h"
#include "Step.h"
#include "TimeControl.h"
#include "Reader_KeyFile.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/tool/Amplitude/Amplitude.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace DGFEM {
namespace {
bool finiteValue(double x) { return std::isfinite(x); }

void checkTable(const std::vector<HeatRow>& rows, bool positive) {
    const HeatRow* prev = nullptr; // 前一温度点
    for (const auto& row : rows) {
        if (!std::isfinite(row.value) || (positive && row.value <= 0.) ||
            !std::isfinite(row.nu) || row.nu <= -1. || row.nu >= .5 ||
            (row.temp && !std::isfinite(*row.temp)) ||
            (rows.size()>1 && !row.temp) || (prev && row.temp <= prev->temp))
            throw std::invalid_argument("invalid thermal material table");
        prev = &row;
    }
}

// 单行取常量，越界保持端点，表内分段线性插值。
HeatRow lookup(const std::vector<HeatRow>& rows, double t) {
    std::size_t lo, hi, mid; // 温度所在区间
    double w; // 右端权重
    if (rows.empty() || !std::isfinite(t))
        throw std::invalid_argument("missing thermal property or nonfinite temperature");
    if (rows.size()==1 || t<=*rows.front().temp) return rows.front();
    if (t>=*rows.back().temp) return rows.back();
    lo = 0;
    hi = rows.size()-1;
    while (hi-lo>1) {
        mid = lo+(hi-lo)/2;
        if (t<*rows[mid].temp) hi = mid;
        else lo = mid;
    }
    w = (t-*rows[lo].temp)/(*rows[hi].temp-*rows[lo].temp);
    return {(1.-w)*rows[lo].value+w*rows[hi].value, t, (1.-w)*rows[lo].nu+w*rows[hi].nu};
}
}

void Material::setHeat(const HeatProps& props) {
    checkTable(props.rho,true);
    checkTable(props.cp,true);
    checkTable(props.cond,true);
    checkTable(props.alpha,false);
    checkTable(props.elastic,true);
    if (props.hardJC) {
        const auto& jc = *props.hardJC;
        if (!(jc[0]>0.) || jc[1]<0. || !(jc[2]>0.) || jc[3]<0. ||
            !(jc[4]>jc[5]) ||
            !std::all_of(jc.begin(),jc.end(),finiteValue))
            throw std::invalid_argument("invalid Johnson-Cook plasticity parameters");
    }
    if (props.rateJC) {
        const auto& rate = *props.rateJC;
        if (rate[0]<0. || !(rate[1]>0.) ||
            !std::all_of(rate.begin(),rate.end(),finiteValue))
            throw std::invalid_argument("invalid Johnson-Cook rate parameters");
    }
    if (props.inelasticHeatFraction &&
        (!std::isfinite(*props.inelasticHeatFraction) ||
         *props.inelasticHeatFraction<0. || *props.inelasticHeatFraction>1.))
        throw std::invalid_argument("inelastic heat fraction must be between zero and one");
    heat_ = props;
}

double Material::densityAt(double t) const {
    return heat_.rho.empty() ? density() : lookup(heat_.rho,t).value;
}

double Material::conductAt(double t) const { return lookup(heat_.cond,t).value; }
double Material::heatCapAt(double t) const { return lookup(heat_.cp,t).value; }
double Material::expandAt(double t) const {
    return heat_.alpha.empty() ? 0. : lookup(heat_.alpha,t).value;
}

std::array<double,2> Material::elasticAt(double t) const {
    HeatRow row;
    if (heat_.elastic.empty()) return {young(),poisson()};
    row = lookup(heat_.elastic,t);
    return {row.value,row.nu};
}

// 同一步内同名热源相加，后一步只替换同一目标与同一载荷类型。
// 保留定义步，使继承来的局部集合仍按原作用域解析。
static std::vector<std::pair<const Step*,HeatLoad>> activeFlux(
        const std::vector<Step*>& steps, const Step* step) {
    std::vector<std::pair<const Step*,HeatLoad>> loads;
    auto end = std::find(steps.begin(),steps.end(),step);
    if (end==steps.end()) {
        for (const auto& src : step->heat().sources) loads.emplace_back(step,src);
        return loads;
    }
    auto first = end;
    while (first!=steps.begin() && !(*first)->heat().fluxNew.value_or(false)) --first;
    std::map<std::pair<std::string,std::string>,std::size_t> index;
    for (auto it=first; it!=end+1; ++it) {
        for (const auto& src : (*it)->heat().sources) {
            const auto key = std::make_pair(Reader_KeyFile::labelKey(src.target),src.face);
            const auto pos = index.emplace(key,loads.size());
            if (pos.second) loads.emplace_back(*it,src);
            else {
                auto& old = loads[pos.first->second];
                if (old.first==*it) old.second.value += src.value;
                else old = {*it,src};
            }
        }
    }
    return loads;
}

void FemModle::bindFilms(const Step& step) {
    films_.clear();
    std::map<std::string,std::pair<const Step*,const FilmBC*>> active;
    for (const Step* src : steps_) {
        if (src->heat().filmNew.value_or(false)) active.clear();
        for (const auto& film : src->heat().films)
            active[Reader_KeyFile::labelKey(film.surface)] = {src,&film};
        if (src==&step) break;
    }
    for (const auto& item : active) {
        const auto [src,bc] = item.second;
        const auto* sink = bc->sinkAmp.empty() ? nullptr : findAmplitude(bc->sinkAmp);
        const auto* film = bc->filmAmp.empty() ? nullptr : findAmplitude(bc->filmAmp);
        if ((!bc->sinkAmp.empty() && !sink) || (!bc->filmAmp.empty() && !film))
            throw std::runtime_error("unknown SFILM amplitude on "+bc->surface);
        auto faces = loadFaces(bc->surface,src);
        if (faces.empty()) throw std::runtime_error("empty SFILM surface "+bc->surface);
        films_.push_back({bc,src,sink,film,std::move(faces)});
    }
}

static double filmValue(double value, const Amplitude* amp, const Step& step, const Step& src) {
    if (!amp) return value;
    const auto& clock = *step.timeControl();
    double time = &src==&step ? clock.currentTime() : src.timePeriod();
    if (amp->timeMode()==Amplitude::TimeMode::TotalTime) time = clock.analysisTime();
    const double factor = amp->evaluate(time);
    return amp->valueMode()==Amplitude::ValueMode::Absolute ? factor : value*factor;
}

void FemModle::applyFilms(const Step& step, std::vector<HeatSlot>& slots,
                          const std::vector<std::size_t>& index, std::vector<double>& maxFilm) const {
    for (const auto& film : films_) {
        const auto& bc = *film.data;
        const double sink = filmValue(bc.sink,film.sinkAmp,step,*film.scope);
        const double h = filmValue(bc.coeff,film.filmAmp,step,*film.scope);
        if (!std::isfinite(sink) || sink<absZero_ || !std::isfinite(h) || h<0.)
            throw std::runtime_error("invalid SFILM temperature or coefficient on "+bc.surface);
        for (const auto& face : film.faces) {
            const Element& el = *face.elem;
            if (!el.meshActive()) continue;
            // 用单元自己的单位面热流积分得到当前面积权重，再按行和集中对流矩阵。
            const auto area = el.heatLoad({{},face.face,1.});
            const int count = el.numNodes();
            for (int a=0; a<count; ++a) {
                if (area.at(a)==0.) continue;
                const Node* nd = el.node(a);
                const int eq = nd->solveDof(Node::kDofTemperature);
                auto& slot = slots.at(index.at(eq));
                const double cover = bc.touching ? contact_.covered(&el,face.face,nd) : 0.;
                const double coeff = h*(1.-cover);
                auto& peak = maxFilm.at(el.globalElementId());
                peak = std::max(peak,coeff);
                const double k = coeff*area[a];
                const double power = k*(sink-nd->temp());
                slot.onFilm = true;
                slot.filmK += k;
                slot.film += power;
            }
        }
    }
}

double FemModle::assembleHeat(const Step* step, std::array<std::vector<double>,2>* bfHist) {
    std::vector<HeatSlot> slots; // 临时结果，校验通过后一次提交
    std::vector<double> body; // 按热槽累加当前构形下的 BF 节点功率
    std::vector<std::size_t> index; // 当前求解槽到热槽，0 号不使用
    HeatTerms terms;
    double dt; // 所有活动热单元的最小稳定步长
    int eq;
    if (!dofManager_.ready()) throw std::logic_error("heat assembly requires a current DOF layout");
    index.resize(dofManager_.numDofs()+1,std::numeric_limits<std::size_t>::max());
    slots.reserve(heatSlots_.size());
    // 下一步第 0 帧没有经过新增量。仍受温度约束的节点沿用已接受的反热流，
    // 不把反热流叠加进新装配的功率。当前热力求解保持跨步热槽顺序不变。
    const auto* clock = step ? step->timeControl() : nullptr;
    const bool carry = clock && clock->stepStart()>0. && clock->currentTime()==0.;
    for (const Node* nd : nodes_) {
        eq = nd->solveDof(Node::kDofTemperature);
        if (!nd->meshActive() || eq<=0) continue;
        const auto pos = slots.size();
        index.at(eq) = pos;
        slots.push_back({nd->getId()});
        if (carry) {
            const auto& last = heatSlots_.at(pos);
            if (last.nodeId!=nd->getId()) throw std::logic_error("temperature layout changed across steps");
            if (nodeBC(eq-1)) slots.back().reaction = last.reaction;
            // 摩擦热由各接触域按自身换步策略装配，避免重复叠加上一步的节点合计。
        }
    }
    if (slots.empty()) throw std::logic_error("no active temperatures");
    // 单元稳定性取各面最大有效换热系数。实际热功率仍逐面累加。
    std::vector<double> maxFilm;
    if (step && !films_.empty()) {
        maxFilm.resize(elementPtrs_.size()+1);
        applyFilms(*step,slots,index,maxFilm);
    }
    dt = std::numeric_limits<double>::max();
    double elemCap = dt;
    for (Element* elem : elementPtrs_) {
        if (!elem->meshActive() || !elem->hasHeat()) continue;
        try {
            terms = elem->heatTerms();
            dt = std::min(dt,terms.dt);
            const double h = maxFilm.empty() ? 0. : maxFilm.at(elem->globalElementId());
            const double freq = terms.diffRate+h*terms.filmRate;
            if (!std::isfinite(freq) || freq<0.)
                throw std::runtime_error("invalid thermal frequency");
            elem->heatDt_ = freq>0. ? 1./freq : terms.dt;
            elemCap = std::min(elemCap,elem->heatDt_);
            const int count = elem->numNodes();
            for (int a=0; a<count; ++a) {
                eq = elem->node(a)->solveDof(Node::kDofTemperature);
                if (eq<=0) throw std::logic_error("missing independent temperature DOF");
                auto& slot = slots.at(index.at(eq));
                slot.capacity += terms.capacity.at(a);
                // 时刻 n 的净功率用于当前反热流及下一次前向温度更新。
                slot.power += terms.plastic.at(a)-terms.outflow.at(a);
            }
        } catch (const std::exception& e) {
            throw std::runtime_error("thermal element global ID " +
                std::to_string(elem->globalElementId()) + ": " + e.what());
        }
    }
    if (step) {
        if (!maxFilm.empty()) for (auto& slot : slots) slot.power += slot.film;
        const double used = clock && clock->currentTime()>0. ? clock->usedDt() : 0.;
        contact_.addHeat(slots,index,used);
        for (const auto& [scope,src] : activeFlux(steps_,step)) {
            const bool track = bfHist && src.face=="BF";
            if (track && body.empty()) body.resize(slots.size());
            const auto group = resolveElementTarget(src.target,scope);
            if (group.empty()) throw std::runtime_error("empty heat load target " + src.target);
            for (const Element* elem : group) {
                if (!elem->meshActive()) continue;
                const auto input = elem->heatLoad(src);
                const int count = elem->numNodes();
                for (int a=0; a<count; ++a) {
                    eq = elem->node(a)->solveDof(Node::kDofTemperature);
                    const auto idx = index.at(eq);
                    if (track) body.at(idx) += input.at(a);
                    else slots.at(idx).power += input.at(a);
                }
            }
        }
    }
    // Abaqus/Explicit 变速拉伸与跨步 BF 对照：时刻 n 的体热源功率
    // 使用 max(0,n-2) 构形，供该时刻的 RFL 和下一增量温升共用。
    // 仅限步内恒定 BF、固定热槽布局。面热流与导热仍使用当前构形。
    if (!body.empty()) {
        const auto& prev = (*bfHist)[0];
        if (!prev.empty() && prev.size()!=body.size())
            throw std::logic_error("temperature layout changed during BF integration");
        for (std::size_t i=0; i<body.size(); ++i) {
            if (!std::isfinite(body[i])) throw std::runtime_error("invalid body heat input");
            slots[i].power += prev.empty() ? body[i] : prev[i];
        }
    }
    double rate = 0.;
    for (const auto& slot : slots) {
        if (!(slot.capacity>0.) || !std::isfinite(slot.capacity) || !std::isfinite(slot.power) ||
            !std::isfinite(slot.fricRate) || !std::isfinite(slot.filmK))
            throw std::runtime_error("invalid thermal assembly at node " + std::to_string(slot.nodeId));
        rate = std::max(rate,slot.filmK/slot.capacity);
    }
    // 导热频率上界叠加集中对流项，纯对流时限制到 C/(h A)，防止一步越过环境温度。
    if (rate>0.) dt = 1./(1./dt+rate);
    // 同时满足单元波长估计与装配后的节点上界，防止多个面叠加时高估步长。
    dt = std::min(dt,elemCap);
    if (!body.empty()) {
        if ((*bfHist)[0].empty()) (*bfHist)[0] = body;
        else (*bfHist)[0].swap((*bfHist)[1]);
        (*bfHist)[1].swap(body);
    }
    heatSlots_.swap(slots);
    return dt;
}
} // namespace DGFEM
