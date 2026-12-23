#include "MassScaleManager.h"
#include "VariableMassScaling.h"
#include "Step.h"
#include "TimeControl.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/Interaction/Binding/RigidBody.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace DGFEM {
std::string VariableMassScaling::summary() const {
    std::ostringstream out;
    out << "VARIABLE " << type() << " ELSET=" << (elset().empty() ? "ALL" : elset());
    if (frequency()) out << " FREQUENCY=" << frequency();
    if (intervals()) out << " NUMBER INTERVAL=" << intervals();
    if (dt_>0.) out << " DT=" << dt_;
    return out.str();
}

std::string RollingMassScaling::summary() const {
    std::ostringstream out;
    out << VariableMassScaling::summary() << " feed=" << feed_ << " length=" << length_
        << " section=" << count_;
    return out.str();
}

double RollingMassScaling::targetDt(double speed) const {
    // 根据短程基准辨识的进给时间尺度。静止时使用名义速度，低速时限制目标上界。
    const double v = speed>0. ? std::max(speed,.1*feed_) : feed_;
    return length_/count_/v;
}

void MassScaleManager::reset(FemModle& model) {
    *this = MassScaleManager{};
    for (auto* el : model.elements()) {
        el->massScale_ = 1.;
        el->elemDt_ = 0.;
        el->heatDt_ = 0.;
    }
}

double MassScaleManager::massChange() const {
    return total_>0. ? 100.*added_/total_ : 0.;
}

void MassScaleManager::limits(double mech, double contact) {
    mechDt_ = std::isfinite(mech) ? mech : 0.;
    contDt_ = contact;
}

void MassScaleManager::capture(const FemModle& model) {
    if (model.massScalings().empty()) return;
    before_.resize(model.elements().size()+1);
    for (const auto* el : model.elements())
        before_.at(el->globalElementId()) = {el->massScale(),el->coupledDt()};
}

double MassScaleManager::usedScale(const Element& elem) const {
    if (before_.empty()) return elem.massScale();
    return before_.at(elem.globalElementId())[0];
}

double MassScaleManager::usedDt(const Element& elem) const {
    if (before_.empty()) return elem.coupledDt();
    const double dt = before_.at(elem.globalElementId())[1];
    return dt>0. ? dt : elem.elementDt()/std::sqrt(elem.massScale());
}

double MassScaleManager::speed(const Group& group) {
    std::unordered_set<const Node*> seen;
    double sum = 0.;
    for (const auto* el : group.cells) {
        for (const auto* nd : el->nodes()) {
            if (!seen.insert(nd).second) continue;
            for (int i=0; i<3; ++i) {
                const double v = nd->dofVel(i);
                sum += v*v;
            }
        }
    }
    return std::sqrt(sum/seen.size());
}

void MassScaleManager::beginStep(FemModle& model, const Step& step) {
    const auto& defs = step.massScalings();
    updates_ = 0;
    // 省略关键字继承调度。空关键字关闭调度，保留已装配的惯性。
    if (!defs.empty()) groups_.clear();
    std::unordered_set<const Element*> used;
    for (const auto* def : defs) {
        const auto* rule = def->variable();
        if (!rule) throw std::invalid_argument("expected variable mass scaling");
        if (rule->type()=="OFF") {
            if (defs.size()!=1) throw std::invalid_argument("bare mass scaling must be the only definition");
            break;
        }
        std::unordered_set<const Element*> scope;
        if (!rule->elset().empty()) {
            const auto list = model.resolveElementTarget(rule->elset(),&step);
            scope.insert(list.begin(),list.end());
        }
        Group group{rule,{}};
        for (auto* el : model.elements()) {
            if (!el->meshActive() || el->rigid()) continue;
            if (!rule->elset().empty() && !scope.count(el)) continue;
            if (!used.insert(el).second) throw std::invalid_argument("overlapping variable mass scaling regions");
            group.cells.push_back(el);
        }
        if (group.cells.empty()) throw std::invalid_argument("no deformable elements for mass scaling "+rule->elset());
        groups_.push_back(std::move(group));
    }

    if (!groups_.empty() && physical_.empty()) {
        physical_.reserve(model.nodes().size());
        for (const auto* nd : model.nodes()) {
            const double m = nd->meshActive() && !nd->rigid() ? nd->dofMass(0) : 0.;
            physical_.push_back(m);
            total_ += m;
        }
        for (const auto& body : model.bodies()) total_ += body->mass();
        if (!(total_>0.) || !std::isfinite(total_)) throw std::runtime_error("invalid physical model mass");
    }
    model.syncContactMass(physical_);
    enabled_ = !groups_.empty();
    for (auto& group : groups_) {
        group.mark = 0;
        group.target = group.rule->targetDt(speed(group));
        if (!(group.target>0.) || !std::isfinite(group.target))
            throw std::invalid_argument("invalid mass scaling target");
    }
    if (enabled_) assemble(model,step,true);
    // 步初倍率已经更新。此时上次使用的稳定增量仍属于前一步，首步回读物理值。
    capture(model);
}

bool MassScaleManager::due(Group& group, const Step& step) {
    const auto& clock = *step.timeControl();
    const int freq = group.rule->frequency();
    if (freq) return (clock.stepCount()+1)%freq==0;
    // 一个增量跨过多个时间标记时只更新一次。区间不强制截断积分步长。
    const int count = group.rule->intervals();
    const double pos = clock.currentTime()/clock.totalTime()*count;
    const double tol = 8.*std::numeric_limits<double>::epsilon()*count;
    const int mark = static_cast<int>(std::min(pos+tol,static_cast<double>(count)));
    if (mark<=group.mark) return false;
    group.mark = mark;
    return true;
}

void MassScaleManager::update(FemModle& model, const Step& step) {
    capture(model);
    if (enabled_) assemble(model,step,false);
}

void MassScaleManager::assemble(FemModle& model, const Step& step, bool initial) {
    // 先算全组的绝对倍率，然后一次替换节点质量。共享节点只累计各单元自己的贡献。
    std::vector<std::pair<Element*,double>> changes;
    bool check = false;
    for (auto& group : groups_) {
        if (!initial && !due(group,step)) continue;
        check = true;
        for (auto* el : group.cells) {
            const double raw = el->rawTimeInc(step,*step.timeControl());
            const double r = group.target/raw;
            if (!(raw>0.) || !std::isfinite(raw) || !std::isfinite(r*r))
                throw std::runtime_error("invalid element mass scaling factor");
            double factor = std::max(1.,r*r);
            if (group.rule->type()=="BELOW MIN") factor = std::max(el->massScale_,factor);
            if (factor!=el->massScale_) changes.emplace_back(el,factor);
        }
    }
    if (check) ++updates_;
    if (changes.empty()) return;

    std::vector<double> old;
    old.reserve(model.nodes().size());
    for (const auto* nd : model.nodes()) old.push_back(nd->dofMass(0));
    for (auto& item : changes) std::swap(item.first->massScale_,item.second);
    try {
        model.assembleMass(false);
    } catch (...) {
        for (auto& item : changes) std::swap(item.first->massScale_,item.second);
        throw;
    }
    added_ = 0.;
    const auto& nodes = model.nodes();
    for (std::size_t j=0; j<nodes.size(); ++j) {
        const Node* nd = nodes[j];
        if (!nd->meshActive() || nd->rigid()) continue;
        const double m = nd->dofMass(0);
        const double dm = m-old[j];
        added_ += m-physical_[j];
        // 保持速度连续，单独记录质量改变带来的动量和动能，不转成热量。
        for (int i=0; i<3; ++i) {
            const double v = initial ? nd->dofVel(i) : nd->dofVelHalf(i);
            impulse_[i] += dm*v;
            if (initial && step.timeControl()->stepStart()==0.) initKE_ += .5*dm*v*v;
            else work_ += .5*dm*v*v;
        }
    }
}
} // namespace DGFEM
