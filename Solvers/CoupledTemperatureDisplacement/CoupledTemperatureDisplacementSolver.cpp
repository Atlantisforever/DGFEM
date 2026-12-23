#include "CoupledTemperatureDisplacementSolver.h"
#include "Core/Element.h"
#include "Core/Material.h"
#include "Core/Section.h"
#include "Core/Step.h"
#include "Core/TimeControl.h"
#include "Output/FieldOutputSchedule.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace DGFEM {

// 热方程的导热和外热源取增量起点。显式塑性耗散沿用上一个已接受增量，
// 可逆热弹性交换则由当前增量的应力修正。work 已是能量，不再乘 dt。
void FemModle::advanceHeat(const Step& step, const std::vector<double>& start,
                           const std::vector<double>& input, const std::vector<double>& work,
                           double& residual, bool accept) {
    const TimeControl& clock = *step.timeControl();
    double dt, value, error;
    dt = clock.usedDt();
    residual = 0.;
    for (std::size_t i=0; i<heatSlots_.size(); ++i) {
        HeatSlot& slot = heatSlots_[i];
        Node* nd = findNode(slot.nodeId);
        const int eq = nd->solveDof(Node::kDofTemperature);
        const auto* bc = nodeBC(eq-1);
        if (accept) {
            if (bc) {
                // 起点温度已包含边界跳变，只计算本增量内的实际变化。
                const double jump = nd->temp()-start[i];
                slot.reaction = (slot.capacity*jump-work[eq])/dt-slot.power-slot.fricRate;
            }
            continue;
        }
        value = bc ? bcValue(*bc,clock.currentTime(),clock) : input[i];
        if (!bc && !work.empty()) value += work[eq]/slot.capacity;
        if (!std::isfinite(value) || value<absZero_)
            throw std::runtime_error("invalid absolute temperature at node " + std::to_string(slot.nodeId));
        error = std::abs(value-nd->temp());
        residual = std::max(residual,error/std::max(1.,std::abs(value-absZero_)));
    }
    // 若已收敛，保留刚刚产生内力和应力的同一温度，避免最后一次修正引入偏差。
    // 空 work 表示初次预测，微弱热源也必须逐步累加。
    if (accept || (!work.empty() && residual<=1.e-12)) return;
    for (std::size_t i=0; i<heatSlots_.size(); ++i) {
        const HeatSlot& slot = heatSlots_[i];
        Node* nd = findNode(slot.nodeId);
        const int eq = nd->solveDof(Node::kDofTemperature);
        const auto* bc = nodeBC(eq-1);
        value = bc ? bcValue(*bc,clock.currentTime(),clock) : input[i];
        if (!bc && !work.empty()) value += work[eq]/slot.capacity;
        nd->setDof(Node::kDofTemperature,value);
    }
}

namespace {
double trace(const MaterialPointState& point) {
    return point.stress(0)+point.stress(1)+point.stress(2);
}

// 当前单点热力实体按容量权重装配，单元热量只分配一次。
void distribute(const Element& el, const HeatTerms& heat, double energy,
                std::vector<double>& work) {
    double total;
    total = 0.;
    const int count = el.numNodes();
    for (int a=0; a<count; ++a) total += heat.capacity[a];
    for (int a=0; a<count; ++a) {
        const int eq = el.node(a)->solveDof(Node::kDofTemperature);
        work.at(eq) += energy*heat.capacity[a]/total;
    }
}

// 直接控制按整个分析步等分，避免最后一个增量过短。
double fixedStep(const Step& step) {
    const double cap = step.heat().fixedDt;
    if (cap<=0.) return 0.;
    const double ratio = step.timePeriod()/cap;
    const double tol = 4.*std::numeric_limits<double>::epsilon()*ratio;
    const double count = std::max(1.,std::ceil(ratio-tol));
    if (!std::isfinite(ratio) || count>std::numeric_limits<int>::max())
        throw std::runtime_error("invalid coupled increment count");
    return step.timePeriod()/count;
}

void chooseDt(const Step& step, TimeControl& clock, double heatDt, double fixed,
              const MassScaleManager& ms) {
    const double limit = std::min(clock.dt(),heatDt);
    const double remain = clock.totalTime()-clock.currentTime();
    double dt = fixed;
    if (fixed>0.) {
        if (std::min(fixed,remain)>limit*(1.+1.e-12)) {
            std::ostringstream msg;
            msg << "requested increment exceeds thermal or mechanical stability limit"
                << " requested=" << fixed << " limit=" << limit << " mechanical=" << ms.mechDt()
                << " contact=" << ms.contactDt() << " thermal=" << heatDt;
            throw std::runtime_error(msg.str());
        }
    } else {
        dt = .9*limit;
        if (step.maxTimeIncrement()>0.) dt = std::min(dt,step.maxTimeIncrement());
        // 自动步长末端若余量在 (1,1.5] 个增量之间，分两次推进。
        // 下一增量仍重新检查热学与力学稳定性。整除时不引入额外半步。
        const double tol = 4.*std::numeric_limits<double>::epsilon()*clock.totalTime();
        if (remain>dt+tol && remain<=1.5*dt+tol) dt = .5*remain;
    }
    clock.setDt(dt,limit);
}
}

void CoupledTemperatureDisplacementSolver::weldEnergy(const std::vector<Element*>&,
        const std::vector<HeatTerms>&, const Step&, std::vector<double>&) const {
    throw std::logic_error("DGFEM WELD SOURCE requires SysWeldSolver");
}

void CoupledTemperatureDisplacementSolver::solve(FemModle& model, Step& step) {
    std::vector<Element*> solids; // 参与计算的单点热力实体
    std::vector<double> start, input, work, oldT, oldS;
    std::vector<std::unique_ptr<MaterialPointState>> saved;
    std::vector<HeatTerms> fields;
    std::array<std::vector<double>,2> bfHist; // 每步重新初始化，材料迭代中不推进
    double heatDt, error;
    double carry = 0.; // 本分析步时间累加的低位舍入误差
    bool feedback = false;
    if (!step.heat().explicitTD || !step.timeControl() || !model.dofManager().ready())
        throw std::logic_error("expected an initialized explicit thermal step");
    TimeControl& clock = *step.timeControl();
    const double fixed = fixedStep(step);
    FieldOutputSchedule field(step,model.steps());
    auto& output = model.output();
    clock.setTimeMark(field.exactMark());
    clock.setMaxDt(step.maxTimeIncrement());
    model.initModelState(step);
    model.assembleMass();
    // 保留边界跳变前的材料温度，首增量的热应变要包含该跳变。
    for (Element* el : model.elements()) {
        // 刚体只跳过本构试算。assembleHeat 仍对其全部网格节点装配导热。
        if (!el->meshActive() || el->rigid()) continue;
        // 温度反馈和塑性功按单积分点装配，不能只取多点单元的第一个点。
        if (el->numIntegrationPoints()!=1 || !el->integrationPointsValid())
            throw std::logic_error("coupled solid requires one initialized material point");
        solids.push_back(el);
        fields.push_back(el->heatTerms());
        const Material& material = *el->section()->material();
        if (step.heat().reversible && !material.heat().alpha.empty())
            feedback = true;
    }
    // 在首次装配前施加步初温度，邻接节点从第一个增量就能收到热流。
    for (Node* nd : model.nodes()) {
        const int eq = nd->solveDof(Node::kDofTemperature);
        if (!nd->meshActive() || eq<=0) continue;
        if (!std::isfinite(nd->temp()) || nd->temp()<model.absZero())
            throw std::runtime_error("invalid initial temperature");
        const auto* bc = model.nodeBC(eq-1);
        if (!bc) continue;
        const double temp = model.bcValue(*bc,clock.currentTime(),clock);
        if (!std::isfinite(temp) || temp<model.absZero())
            throw std::runtime_error("invalid prescribed initial temperature");
        nd->setDof(Node::kDofTemperature,temp);
    }
    for (std::size_t e=0; e<solids.size(); ++e) {
        Element& el = *solids[e];
        const double temp = el.heatTerms().temp;
        el.setHeatTrial(fields[e].temp,temp);
        if (clock.stepStart()==0.)
            el.section()->material()->initThermalPoint(temp,*el.integrationPoint(0));
    }
    model.scaling().beginStep(model,step);
    model.assembleForces(step,&clock);
    // 先取得当前闭合状态。零时长不累计滑移功，预测模式只替换下一增量的待施加热量。
    heatDt = model.assembleHeat(&step,&bfHist);
    model.scaling().thermal(heatDt);
    model.acceptContact();
    chooseDt(step,clock,heatDt,fixed,model.scaling());
    model.calcAccel();
    model.initAccelBC(&clock);
    for (const auto& body : model.bodies()) body->dynamics(model,0.);
    // 步初帧包含本步边界和刚体状态，后续步沿用上一分析步的构形。
    observeState(model,clock.analysisTime());
    output.writeFrame(model,step,clock,field.initial());
    start.resize(model.heatSlots().size());
    input.resize(start.size());
    work.resize(model.dofManager().numDofs()+1);
    std::vector<double> source;
    if (step.heat().weldSource) source.resize(work.size());
    oldT.resize(solids.size());
    if (feedback) {
        oldS.resize(solids.size());
        saved.resize(solids.size());
    }

    while (clock.currentTime()<clock.totalTime()) {
        clock.updateTime(&carry);
        if (!source.empty()) weldEnergy(solids,fields,step,source);
        // 同一时刻的质量、力、容量和热功率分别预测半步速度与新温度。
        for (std::size_t i=0; i<start.size(); ++i) {
            const auto& slot = model.heatSlots()[i];
            start[i] = model.findNode(slot.nodeId)->temp();
            // 与显式热流同一时序。摩擦项已是上次接受的能量，变步长时不能再乘 dt。
            input[i] = start[i]+(clock.usedDt()*slot.power+slot.fric)/slot.capacity;
            if (!source.empty()) {
                const int eq = model.findNode(slot.nodeId)->solveDof(Node::kDofTemperature);
                input[i] += source.at(eq)/slot.capacity;
            }
        }
        // 塑性热已按已接受增量的功率装入 slot.power。
        // 即使跨 Step 改变步长，温升也使用本次实际 dt。
        for (std::size_t e=0; e<solids.size(); ++e) {
            oldT[e] = fields[e].temp;
            if (feedback) oldS[e] = trace(*solids[e]->integrationPoint(0));
        }
        model.updataHalfVel(&clock);
        model.applyHalfVBC(&clock,step);
        model.updataDisp(&clock);
        std::fill(work.begin(),work.end(),0.);
        model.advanceHeat(step,start,input,{},error,false);

        // 中心差分已确定本增量末构形。只迭代同一增量内的温度与应力，
        // 每次重算前恢复已接受的材料点，避免累计虚假的应变与热量。
        for (int iter=0; ; ++iter) {
            for (std::size_t e=0; e<solids.size(); ++e) {
                fields[e] = solids[e]->heatTerms();
                solids[e]->setHeatTrial(oldT[e],fields[e].temp);
                if (feedback) saved[e] = solids[e]->integrationPoint(0)->makeTrial();
            }
            // 同一增量的热力迭代共用一个质量矩阵，避免重复计入附加动能。
            if (iter==0) model.scaling().update(model,step);
            if (!feedback) {
                model.assembleForces(step,&clock);
                break;
            }
            // 迭代中途温度越界或某个单元更新失败时，也要撤销试算的塑性历史。
            try {
                model.assembleForces(step,&clock);
                std::fill(work.begin(),work.end(),0.);
                for (std::size_t e=0; e<solids.size(); ++e) {
                    const Element& el = *solids[e];
                    const Material& mat = *el.section()->material();
                    const double mid = .5*(oldT[e]+fields[e].temp);
                    const double delta = trace(*el.integrationPoint(0))-oldS[e];
                    const double rev = -(mid-model.absZero())*mat.expandAt(mid)*fields[e].volume*delta;
                    distribute(el,fields[e],rev,work);
                }
                model.advanceHeat(step,start,input,work,error,false);
            } catch (...) {
                for (std::size_t e=0; e<solids.size(); ++e)
                    solids[e]->integrationPoint(0)->commitTrial(*saved[e]);
                throw;
            }
            if (error<=1.e-12) break;
            for (std::size_t e=0; e<solids.size(); ++e)
                solids[e]->integrationPoint(0)->commitTrial(*saved[e]);
            if (iter>=31) throw std::runtime_error("thermoelastic iteration failed to converge");
        }
        model.calcAccel();
        model.applyAccelBC(&clock);
        model.updataVel(&clock);
        // 参考点给定分量已就绪。自由分量由刚体耦合质量矩阵统一求解。
        for (const auto& body : model.bodies()) body->dynamics(model,clock.halfDt());
        heatDt = model.assembleHeat(&step,&bfHist);
        model.scaling().thermal(heatDt);
        // 当前塑性生热已经装配到节点功率，work 只含可逆交换量。
        // The predictor already includes the source. Include it once in prescribed-temperature reactions.
        for (std::size_t i=0; i<source.size(); ++i) work[i] += source[i];
        model.advanceHeat(step,start,input,work,error,true);
        // 热力迭代收敛后，每个增量仅提交一次黏着历史与摩擦耗散。
        model.acceptContact();
        clock.upCounter();
        observeState(model,clock.analysisTime());
        // 仅在热力迭代收敛、反力和反热流均已更新后输出。
        const bool finished = clock.currentTime()>=clock.totalTime();
        const auto due = field.advance(clock,finished);
        clock.setTimeMark(field.exactMark());
        output.writeFrame(model,step,clock,due);
        if (!finished) chooseDt(step,clock,heatDt,fixed,model.scaling());
    }
    std::cout << "[Thermoelastic] " << step.name() << " increments=" << clock.stepCount()
              << " time=" << clock.currentTime() << "\n";
}
} // namespace DGFEM
