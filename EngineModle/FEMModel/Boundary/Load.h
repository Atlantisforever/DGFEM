#pragma once

#include <string>
#include <utility>

namespace DGFEM {

// 载荷基类：集中力、分布力、体力等从此派生
class Load {
public:
    explicit Load(std::string target) : target_(std::move(target)) {}
    virtual ~Load() = default;

    const std::string& target() const { return target_; }

    // 幅值曲线引用（*CLOAD/*DLOAD, AMPLITUDE=xxx；空 = 不使用幅值）
    const std::string& amplitudeName() const { return amplitudeName_; }
    void setAmplitudeName(std::string name) { amplitudeName_ = std::move(name); }

    virtual std::string kind() const = 0;

private:
    std::string target_;        // 类间联络。原始 INP 节点号、单元号或集合名，按载荷类型和作用域解析
    std::string amplitudeName_; // AMPLITUDE= 引用模型持有的幅值曲线
};

// OP=NEW 可以独立出现，清除同类载荷。
class LoadReset final : public Load {
public:
    explicit LoadReset(std::string kind) : Load(""), kind_(std::move(kind)) {}
    std::string kind() const override { return kind_; }
private:
    std::string kind_;
};

// 集中力：*CLOAD  target, dof, magnitude
class ConcentratedLoad : public Load {
public:
    ConcentratedLoad(std::string target, int dof, double magnitude)
        : Load(std::move(target)), dof_(dof), magnitude_(magnitude) {}

    std::string kind() const override { return "CLOAD"; }
    int dof() const { return dof_; }
    double magnitude() const { return magnitude_; }

private:
    int dof_ = 1;
    double magnitude_ = 0.0;
};

// 分布载荷：*DLOAD  elsetOrElem, label(如 P/P1), magnitude
class DistributedLoad : public Load {
public:
    DistributedLoad(std::string target, std::string label, double magnitude, bool surface = false)
        : Load(std::move(target)), label_(std::move(label)), magnitude_(magnitude), surface_(surface) {}

    std::string kind() const override { return surface_ ? "DSLOAD" : "DLOAD"; }
    bool surface() const noexcept { return surface_; }
    const std::string& label() const { return label_; }
    double magnitude() const { return magnitude_; }

private:
    std::string label_;
    double magnitude_ = 0.0;
    bool surface_ = false;
};

} // namespace DGFEM


