#pragma once

#include <string>
#include <vector>
#include <utility>
#include <memory>

#include "../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../EngineModle/FEMModel/Boundary/Load.h"
#include "Solver.h"
#include "BulkViscosity.h"

#include <memory>

namespace DGFEM {

class TimeControl;
class Assembly;
class MassScaling;

// 分析步：对应 Abaqus *STEP；由类型决定调用哪个求解器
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

    // *DYNAMIC, EXPLICIT 的时间参数
    double timePeriod() const { return timePeriod_; }
    void setTimePeriod(double t) { timePeriod_ = t; }

    bool nlgeom() const { return nlgeom_; }
    void setNlgeom(bool v) { nlgeom_ = v; }

    // 输出请求（*OUTPUT/*NODE OUTPUT/*ELEMENT OUTPUT）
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
    const BulkViscosity* bulkViscosity() const { return bulkViscosity_.get(); }

private:
    std::string name_;
    std::string analysisKeyword_;
    Type type_ = Type::Unknown;
    double timePeriod_ = 0.0;
    bool nlgeom_ = false;
    std::unique_ptr<Solver> solverStore_;   // 本步求解器对象（工厂创建注入）
    TimeControl* timeControl_ = nullptr;    // 非拥有：模型级时间控制器
    Assembly* assembly_ = nullptr;          // 非拥有：总装（实例限定目标解析用）
    std::vector<std::string> nodeOutVars_;
    std::vector<std::string> elemOutVars_;
    std::vector<std::string> energyOutVars_;
    std::string elementOutputRegion_;
    int outputFrequency_ = 0;      // 0 = 未指定
    std::string outputMode_ = "FIELD";
    std::vector<std::unique_ptr<BoundaryCondition>> boundaryConditions_;
    std::vector<std::unique_ptr<Load>> loads_;
    std::vector<MassScaling*> massScalings_; // non-owning, model owns the objects
    std::unique_ptr<BulkViscosity> bulkViscosity_;
};

} // namespace DGFEM


