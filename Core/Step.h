#pragma once

#include <string>
#include <vector>
#include <utility>
#include <memory>

#include "../EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "../EngineModle/FEMModel/Boundary/Load.h"

namespace DGFEM {

// 分析步：对应 Abaqus *STEP；由类型决定调用哪个求解器
class Step {
public:
    enum class Type { Static, ExplicitDynamic, Unknown };

    Step(std::string name, Type type) : name_(std::move(name)), type_(type) {}
    Step(const Step&) = delete;
    Step& operator=(const Step&) = delete;
    Step(Step&&) noexcept = default;
    Step& operator=(Step&&) noexcept = default;

    const std::string& name() const { return name_; }
    Type type() const { return type_; }
    std::string typeName() const;

    // *DYNAMIC, EXPLICIT 的时间参数
    double timePeriod() const { return timePeriod_; }
    void setTimePeriod(double t) { timePeriod_ = t; }

    bool nlgeom() const { return nlgeom_; }
    void setNlgeom(bool v) { nlgeom_ = v; }

    // 输出请求（*OUTPUT/*NODE OUTPUT/*ELEMENT OUTPUT）
    void addNodeOutputVars(std::vector<std::string> vars);
    void addElementOutputVars(std::vector<std::string> vars);
    const std::vector<std::string>& nodeOutputVars() const { return nodeOutVars_; }
    const std::vector<std::string>& elementOutputVars() const { return elemOutVars_; }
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

private:
    std::string name_;
    Type type_ = Type::Unknown;
    double timePeriod_ = 0.0;
    bool nlgeom_ = false;
    std::vector<std::string> nodeOutVars_;
    std::vector<std::string> elemOutVars_;
    int outputFrequency_ = 0;      // 0 = 未指定
    std::string outputMode_ = "FIELD";
    std::vector<std::unique_ptr<BoundaryCondition>> boundaryConditions_;
    std::vector<std::unique_ptr<Load>> loads_;
};

} // namespace DGFEM
