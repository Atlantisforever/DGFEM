#pragma once

#include <string>
#include <vector>
#include <utility>
#include <memory>
#include <map>
#include <cstddef>
#include <stdexcept>

#include "../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../EngineModle/FEMModel/Boundary/Load.h"
#include "../EngineModle/FEMModel/tool/set/Sets.h"
#include "Solver.h"
#include "BulkViscosity.h"
#include "ThermalInput.h"

#include <memory>

namespace DGFEM {

class TimeControl;
class Assembly;
class MassScaling;

// *NODE OUTPUT / *ELEMENT OUTPUT 等输出变量请求，归属于前面的 *OUTPUT 请求。
struct OutputVariableRequest {
    std::string keyword;
    std::map<std::string, std::string> options;
    std::vector<std::string> dataLines;
};

// 一个独立的 *OUTPUT, FIELD 或 *OUTPUT, HISTORY 请求及其子请求。
// 保留原始选项和数据行，供后续结果/VTK 输出层按需解释。
struct OutputRequest {
    std::string mode;
    std::map<std::string, std::string> options;
    std::vector<OutputVariableRequest> variables;
};

// 分析步：对应 Abaqus *STEP；由类型决定调用哪个求解器
//
// 成员关系（unique_ptr 拥有 + 裸指针回程）：
//   FemModle -> Step       FemModle::stepStore_（unique_ptr 拥有）/ steps_（遍历视图）
//   Step     -> Solver     solverStore_（unique_ptr 拥有，FemModle::run() 经工厂注入）
//   Step     -> TimeControl timeControl_（非拥有，指向模型级时间控制器）
//   Step     -> Assembly   assembly_（非拥有，由 FemModle 接入；用于解析实例限定目标）
//   Step     -> SetCollection sets_（Step 级集合，边界/载荷按本步作用域解析）
//   Step     -> BoundaryCondition/Load  本步独占持有（unique_ptr）
//   Step     -> MassScaling             massScalings_（非拥有，模型持有对象）
//   实例目标：Assembly::findInstance("I1") -> Instance -> Part -> Node/Element
class Step {
public:
    enum class Type {
        Static, ExplicitDynamic, Buckle,
        CoupledThermalElectrical, CoupledTemperatureDisplacement,
        Frequency, HeatTransfer, Geostatic, Magnetostatic,
        Electromagnetic, Soils, Visco, SteadyStateDynamics,
        Generic, Unknown
    };

    Step(std::string name, Type type) : name_(std::move(name)), type_(type) {}
    Step(const Step&) = delete;
    Step& operator=(const Step&) = delete;
    Step(Step&&) noexcept = default;
    Step& operator=(Step&&) noexcept = default;

    const std::string& name() const { return name_; }
    Type type() const { return type_; }
    // 类型可写：读取到 *STATIC/*DYNAMIC 时就地确定步类型，
    // 不再重建 Step 对象（重建会丢失已挂接的求解器/装配指针）。
    void setType(Type t) { type_ = t; }
    std::string typeName() const;
    const std::string& analysisKeyword() const { return analysisKeyword_; }
    void setAnalysisKeyword(std::string k) { analysisKeyword_ = std::move(k); }

    // ---- 求解器对象（任务要求：Step 内有对应的求解器类对象）----
    // 由 FemModle::run() 经工厂创建后注入；所有权在 Step，指针供访问。
    void setSolver(std::unique_ptr<Solver> solver) { solverStore_ = std::move(solver); }
    Solver*       solver()       { return solverStore_.get(); }
    const Solver* solver() const { return solverStore_.get(); }

    // ---- TimeControl 关联（任务要求：考虑 TimeControl 和 Step 的关系）----
    // 指向模型级时间控制器；run 阶段以本步时长初始化并随本步推进。
    void setTimeControl(TimeControl* tc) { timeControl_ = tc; }
    TimeControl*       timeControl()       { return timeControl_; }
    const TimeControl* timeControl() const { return timeControl_; }

    // ---- Assembly 关联（Step 模块 <-> Assembly 模块的组织关系）----
    // 非拥有指针：本步内的 *BOUNDARY/*CLOAD/*DLOAD 目标可能使用
    // 实例限定名（如 "I1.TIP"），后续阶段经 Assembly::findInstance 解析。
    void setAssembly(Assembly* a) { assembly_ = a; }
    Assembly*       assembly()       { return assembly_; }
    const Assembly* assembly() const { return assembly_; }
    SetCollection& sets() { return sets_; }
    const SetCollection& sets() const { return sets_; }

    // *DYNAMIC, EXPLICIT 的时间参数
    HeatStep& heat() { return heat_; }
    const HeatStep& heat() const { return heat_; }
    double timePeriod() const { return timePeriod_; }
    void setTimePeriod(double t) { timePeriod_ = t; }
    double maxTimeIncrement() const { return maxDt_; }
    void setMaxTimeIncrement(double dt) { maxDt_ = dt; }

    bool nlgeom() const { return nlgeom_; }
    void setNlgeom(bool v) { nlgeom_ = v; }
    bool nlgeomSpecified() const { return nlgeomSpecified_; }
    void setNlgeomFromInput(bool v) { nlgeom_ = v; nlgeomSpecified_ = true; }
    void setDefaultNlgeom(bool v) { if (!nlgeomSpecified_) nlgeom_ = v; }

    // 输出请求（*OUTPUT/*NODE OUTPUT/*ELEMENT OUTPUT）
    std::size_t addOutputRequest(OutputRequest request) {
        outputRequests_.push_back(std::move(request));
        return outputRequests_.size() - 1;
    }
    void addOutputVariableRequest(std::size_t requestIndex, OutputVariableRequest request) {
        if (requestIndex >= outputRequests_.size())
            throw std::out_of_range("Step output request index is out of range");
        outputRequests_[requestIndex].variables.push_back(std::move(request));
    }
    const std::vector<OutputRequest>& outputRequests() const { return outputRequests_; }

    // Legacy aggregate views; they do not retain FIELD/HISTORY grouping or per-request options.
    // Result/VTK output should use outputRequests() as the authoritative representation.
    void addNodeOutputVars(std::vector<std::string> vars);
    void addElementOutputVars(std::vector<std::string> vars);
    void addEnergyOutputVars(std::vector<std::string> vars);
    const std::vector<std::string>& nodeOutputVars() const { return nodeOutVars_; }
    const std::vector<std::string>& elementOutputVars() const { return elemOutVars_; }
    const std::vector<std::string>& energyOutputVars() const { return energyOutVars_; }
    void setElementOutputRegion(std::string region) { elementOutputRegion_ = std::move(region); }
    const std::string& elementOutputRegion() const { return elementOutputRegion_; }
    int outputFrequency() const { return outputFrequency_; }
    void setOutputFrequency(int f) { outputFrequency_ = f; }
    std::string outputMode() const { return outputMode_; }   // FIELD / HISTORY
    void setOutputMode(std::string mode) { outputMode_ = std::move(mode); }

    bool resetBC() const noexcept { return resetBC_; }
    void clearPriorBC() noexcept { resetBC_=true; }
    BoundaryCondition& addBoundaryCondition(std::unique_ptr<BoundaryCondition> bc) {
        BoundaryCondition& ref = *bc;
        boundaryConditions_.push_back(std::move(bc));
        return ref;
    }
    Load& addLoad(std::unique_ptr<Load> load) {
        Load& ref = *load;
        loads_.push_back(std::move(load));
        return ref;
    }
    const std::vector<std::unique_ptr<BoundaryCondition>>& boundaryConditions() const {
        return boundaryConditions_;
    }
    const std::vector<std::unique_ptr<Load>>& loads() const { return loads_; }
    void addMassScaling(MassScaling* scaling) { if (scaling) massScalings_.push_back(scaling); }
    const std::vector<MassScaling*>& massScalings() const { return massScalings_; }
    void setBulkViscosity(std::unique_ptr<BulkViscosity> viscosity) { bulkViscosity_ = std::move(viscosity); }
    const BulkViscosity* bulkViscosity() const {
        if (bulkViscosity_) return bulkViscosity_.get();
        if (type_ != Type::ExplicitDynamic && !heat_.explicitTD) return nullptr;

        static constexpr BulkViscosity defaults;
        return &defaults;
    }

private:
    std::string name_;
    std::string analysisKeyword_;
    Type type_ = Type::Unknown;
    HeatStep heat_;
    double timePeriod_ = 0.0;
    double maxDt_ = 0.0; // 显式自动增量上限，0 表示由稳定性决定
    bool nlgeom_ = false;
    bool nlgeomSpecified_ = false;
    // 类间联络。FemModle 添加 Step 时接入同一 Assembly，供分析步解析实例限定目标。
    std::unique_ptr<Solver> solverStore_;   // Step 持有的求解器，通过 setSolver() 注入
    TimeControl* timeControl_ = nullptr;    // 可通过 setTimeControl() 接入模型的时间控制器，非拥有引用
    Assembly* assembly_ = nullptr;         // 非拥有引用，供查找实例和 Assembly 级集合
    SetCollection sets_;                   // Step 级集合，边界和载荷按当前 Step 的作用域解析目标
    std::vector<std::string> nodeOutVars_;
    std::vector<std::string> elemOutVars_;
    std::vector<std::string> energyOutVars_;
    std::vector<OutputRequest> outputRequests_; // 完整保留 Field/History 请求及各自的变量子请求
    std::string elementOutputRegion_;
    int outputFrequency_ = 0;      // 0 = 未指定
    std::string outputMode_ = "FIELD"; // 兼容旧接口；完整模式以 outputRequests_ 为准
    bool resetBC_=false; // 本步 *BOUNDARY, OP=NEW 替换此前全部约束
    std::vector<std::unique_ptr<BoundaryCondition>> boundaryConditions_; // Step 持有本步边界条件
    std::vector<std::unique_ptr<Load>> loads_;                            // Step 持有本步载荷
    std::vector<MassScaling*> massScalings_;                             // 本步使用的质量缩放，由 FemModle 持有
    std::unique_ptr<BulkViscosity> bulkViscosity_;
};

} // namespace DGFEM


