#pragma once

#include <string>
#include <utility>

namespace DGFEM {

// 边界条件基类（参考 Abaqus：位移边界、速度边界、力边界等从此派生）
class BoundaryCondition {
public:
    BoundaryCondition(std::string target, int firstDof, int lastDof, double value)
        : target_(std::move(target)), firstDof_(firstDof), lastDof_(lastDof), value_(value) {}
    virtual ~BoundaryCondition() = default;

    // 目标可以是节点号字符串或集合名（解析阶段再判定）
    const std::string& target() const { return target_; }
    void setQualifiedTarget(std::string assembly, std::string instance, std::string set) {
        assemblyName_ = std::move(assembly); instanceName_ = std::move(instance); setName_ = std::move(set);
    }
    const std::string& assemblyName() const { return assemblyName_; }
    const std::string& instanceName() const { return instanceName_; }
    const std::string& setName() const { return setName_; }
    int firstDof() const { return firstDof_; }
    int lastDof()  const { return lastDof_; }
    double value() const { return value_; }

    // 幅值曲线引用（*BOUNDARY, AMPLITUDE=xxx；空 = 不使用幅值）
    const std::string& amplitudeName() const { return amplitudeName_; }
    void setAmplitudeName(std::string name) { amplitudeName_ = std::move(name); }

    virtual std::string kind() const = 0;
    // 约束计算使用本增量中点和终点的幅值，返回候选节点值。
    virtual bool isVelocity() const noexcept = 0;
    virtual double halfVel(double mid, double end, double oldDisp, double dt) const noexcept = 0;
    virtual double fullVel(double mid, double end, double half, double dt) const noexcept = 0;
    virtual double endDisp(double end, double disp) const noexcept = 0;

private:
    std::string target_; // 类间联络。原始 INP 目标由 FemModle::resolveNodeTarget() 解析为节点
    int firstDof_ = 1;
    int lastDof_  = 1;
    double value_ = 0.0;
    std::string amplitudeName_; // AMPLITUDE= 引用模型持有的幅值曲线
    std::string assemblyName_;  // 目标所属总装的名称
    std::string instanceName_;  // 目标中的实例限定名
    std::string setName_;       // 目标中的集合名
};

// 位移边界条件：*BOUNDARY, TYPE=DISPLACEMENT（默认类型）
class DisplacementBC : public BoundaryCondition {
public:
    using BoundaryCondition::BoundaryCondition;
    std::string kind() const override { return "DISPLACEMENT"; }
    bool isVelocity() const noexcept override { return false; }
    double halfVel(double, double end, double oldDisp, double dt) const noexcept override {
        return (end - oldDisp) / dt;
    }
    double fullVel(double mid, double end, double half, double dt) const noexcept override {
        return 4.0 * ((end - mid) / dt) - half;
    }
    double endDisp(double end, double) const noexcept override { return end; }
};

// 速度边界条件：*BOUNDARY, TYPE=VELOCITY（显式分析常用）
class VelocityBC : public BoundaryCondition {
public:
    using BoundaryCondition::BoundaryCondition;
    std::string kind() const override { return "VELOCITY"; }
    bool isVelocity() const noexcept override { return true; }
    double halfVel(double mid, double, double, double) const noexcept override { return mid; }
    double fullVel(double, double end, double, double) const noexcept override { return end; }
    double endDisp(double, double disp) const noexcept override { return disp; }
};

} // namespace DGFEM


