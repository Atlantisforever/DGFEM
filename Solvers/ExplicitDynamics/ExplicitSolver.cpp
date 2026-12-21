#include "ExplicitSolver.h"

#include "../../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../../EngineModle/FEMModel/FemModle.h"
#include "../../Output/FieldOutputSchedule.h"

#include <cmath>
#include <stdexcept>

namespace DGFEM {
namespace {

using Vector = std::vector<double>;

template<class Work>
void forNodeDof(const FemModle& model, Work work) {
    for (Node* node : model.nodes()) {
        if (!node->meshActive()) continue;
        for (int comp = 0; comp < Node::kNDof; ++comp) {
            const int eq = node->solveDof(comp);
            if (eq > 0) work(*node, comp, static_cast<std::size_t>(eq - 1));
        }
    }
}

// 增量起点的数据用于计算功，验收失败时恢复节点状态。
struct NodeStart {
    Node::DofMotion motion;
    Node::DofForce force;
};

class IncrNodes {
public:
    IncrNodes(const FemModle& model, std::size_t size) : model_(model), start_(size) {}

    void save() {
        forNodeDof(model_, [&](const Node& node, int comp, std::size_t i) {
            start_[i] = {node.Motion(comp), node.dofForces(comp)};
        });
        pending_ = true;
    }

    const NodeStart& operator[](std::size_t i) const noexcept { return start_[i]; }
    void accept() noexcept { pending_ = false; }

    ~IncrNodes() {
        if (!pending_) return;
        forNodeDof(model_, [&](Node& node, int comp, std::size_t i) {
            const NodeStart& old = start_[i];
            node.setDof(comp, old.motion.disp);
            node.setDofVelHalf(comp, old.motion.halfVel);
            node.setDofForces(comp, old.force);
        });
    }

private:
    const FemModle& model_;
    std::vector<NodeStart> start_;
    bool pending_ = false;
};

void requireFinite(const Vector& values, const char* label) {
    for (double value : values)
        if (!std::isfinite(value)) throw std::runtime_error(std::string("non-finite ") + label);
}

void applyHalfBC(FemModle& model, const TimeControl& clock, Vector& halfVel) {
    const double dt = clock.usedDt();
    const double end = clock.currentTime();
    forNodeDof(model, [&](const Node& node, int comp, std::size_t i) {
        if (const BoundaryCondition* bc = model.nodeBC(i)) {
            const double mid = bc->isVelocity() ? model.bcValue(*bc, clock.halfTime(), clock) : 0.0;
            const double final = bc->isVelocity() ? 0.0 : model.bcValue(*bc, end, clock);
            halfVel[i] = bc->halfVel(mid, final, node.dof(comp), dt);
        }
    });
    requireFinite(halfVel, "half-step velocity");
}

void stageMotion(FemModle& model, const TimeControl& clock, Vector& disp, const Vector& halfVel) {
    forNodeDof(model, [&](Node& node, int comp, std::size_t i) {
        if (const BoundaryCondition* bc = model.nodeBC(i); bc && !bc->isVelocity()) {
            const double value = model.bcValue(*bc, clock.currentTime(), clock);
            disp[i] = bc->endDisp(value, disp[i]);
        }
        node.setMechDisp(comp, disp[i]);
        node.setHalfVel(comp, halfVel[i]);
    });
    requireFinite(disp, "updated displacement");
}

void applyFullBC(FemModle& model, const TimeControl& clock,
                 const Vector& disp, const Vector& halfVel, Vector& vel, Vector& accel) {
    const double dt = clock.usedDt();
    const double end = clock.currentTime();
    forNodeDof(model, [&](const Node& node, int comp, std::size_t i) {
        if (const BoundaryCondition* bc = model.nodeBC(i)) {
            const double mid = bc->isVelocity() ? 0.0 : model.bcValue(*bc, clock.halfTime(), clock);
            const double final = bc->isVelocity() ? model.bcValue(*bc, end, clock) : disp[i];
            vel[i] = bc->fullVel(mid, final, halfVel[i], dt);
            accel[i] = Node::accelFromVel(node.dofVel(comp), vel[i], dt);
        }
    });
    requireFinite(vel, "updated velocity");
    requireFinite(accel, "updated acceleration");
}

void commitState(FemModle& model, const Vector& vel, const Vector& accel) {
    forNodeDof(model, [&](Node& node, int comp, std::size_t i) {
        node.setDofVel(comp, vel[i]);
        node.setDofAccel(comp, accel[i]);
    });
}

} // namespace

std::string ExplicitSolver::name() const {
    return "ExplicitSolver";
}

void ExplicitSolver::updateNodeVel(const FemModle& model, Vector& velocity, const Vector& acceleration,
                                   double halfIncrement) {
    if (velocity.size() != acceleration.size())
        throw std::runtime_error("velocity and acceleration vector sizes differ");
    forNodeDof(model, [&](const Node&, int, std::size_t i) {
        velocity[i] = Node::advanceVel(velocity[i], acceleration[i], halfIncrement);
    });
}

void ExplicitSolver::updateNodeDisp(const Step& step, const FemModle& model,
                                    const Vector& halfVelocity, double dt,
                                    Vector& displacement) const {
    if (displacement.size() != model.dofManager().numDofs() || halfVelocity.size() != displacement.size())
        throw std::runtime_error("displacement and half-step velocity must match the global DOF layout");
    forNodeDof(model, [&](const Node&, int component, std::size_t i) {
        if (step.nlgeom() && component >= Node::kDofRx && halfVelocity[i] != 0.0)
            throw std::runtime_error("finite rotations require a configuration update implementation");
        displacement[i] = Node::advanceDisp(displacement[i], halfVelocity[i], dt);
    });
}

void ExplicitSolver::solve(FemModle& model, Step& step) {
    lastIncrInfo_.reset();
    bool finished = false;

    TimeControl* clock = step.timeControl();
    const DofManager& dofs = model.dofManager();
    if (!clock || !std::isfinite(clock->totalTime()) || clock->totalTime() <= 0.0 ||
        clock->currentTime() != 0.0 || clock->dt() != 0.0 || !std::isfinite(clock->analysisTime())) {
        throw std::runtime_error("explicit step requires an initialized clock and a positive finite duration");
    }
    if (!dofs.ready() || dofs.numDofs() == 0) {
        throw std::runtime_error("explicit step requires an active DOF layout");
    }
    if (!step.massScalings().empty() || !model.massScalings().empty()) {
        throw std::runtime_error("explicit mass scaling is not implemented");
    }
    FieldOutputSchedule field(step);
    clock->setMaxDt(step.maxTimeIncrement());
    clock->setTimeMark(field.exactMark());
    OutputManager& output = model.output();

    // Box 6.1 第 1 步。初始化本分析步的模型状态，并装配质量。
    model.initModelState(step);
    model.assembleMass();

    // 第 2 步。装配步初力，写入节点与首个稳定增量。
    // 接触启用后，首次 getForce 也要用步初构形装配接触力，供初始加速度使用。
    ExplicitStatus& status = output.explicitStatus();
    const Element* critElem;
    critElem = &model.getForce(step, clock);
    status.beginStep(step, *clock);
    status.writeRow(*clock, *critElem, model.kineticEnergy());

    // 第 3 步。节点用已装配的力与质量计算初始加速度。
    model.calcAccel();
    model.initAccelBC(clock);
    model.constrainAccel();
    output.writeFrame(model, step, *clock, field.initial());
    do {
        clock->updateTime();

        model.updataHalfVel(clock);

        model.applyHalfVBC(clock, step);

        model.updataDisp(clock);

        // 节点位移已更新。接触检测使用当前构形，罚接触力在 getForce 内装配后参与 calcAccel。
        critElem = &model.getForce(step, clock);
        model.calcAccel();
        model.applyAccelBC(clock);
        model.constrainAccel();

        // 第 10 步。更新整步速度。
        model.updataVel(clock);

        // 第 11 步。检查本增量能量平衡。
        ModelEnergy energy = model.checkEnergy();

        // 候选提交后才替换当前临界单元。
        if (const Element* next = model.adaptStep(step)) {
            critElem = next;
            energy.kinetic = model.kineticEnergy();
        }

        // 第 12 步。递增增量计数。
        clock->upCounter();
        lastIncrInfo_ = IncrInfo{clock->currentTime(), clock->usedDt()};

        // 第 13 步。处理输出，未到分析步终点则回到第 4 步。
        finished = clock->currentTime() >= clock->totalTime();
        const auto requests = field.advance(*clock, finished);
        clock->setTimeMark(field.exactMark());
        // 保留程序直接设置的旧回调节奏。INP 的 FIELD 请求各自按自己的间隔推进。
        const bool legacy = step.outputRequests().empty();
        const int frequency = legacy ? step.outputFrequency() : 0;
        const bool timeFrame = legacy && clock->shouldOutput();
        const bool outFrame = !requests.empty() || timeFrame ||
                              (frequency > 0 && clock->stepCount() % frequency == 0) ||
                              (legacy && finished && (frequency > 0 || clock->outputInterval() > 0.0));
        if (outFrame) {
            if (timeFrame) {
                clock->markOutput();
            }
            frameReady(model, step, energy);
            output.writeFrame(model, step, *clock, requests);
        }
        if (status.due(*clock, outFrame, finished)) {
            status.writeRow(*clock, *critElem, energy.kinetic);
        }
    } while (!finished);
}

} // namespace DGFEM
