#pragma once

#include "Amplitude.h"

namespace DGFEM {

// DEFINITION=SOLUTION DEPENDENT：解相关幅值（Abaqus 2016 关键字手册 ch01abk10）
//
// 单行数据（3 个值，均有默认）：
//   初值（默认 1.0）、下限（默认 0.1）、上限（默认 1000.0）
//
// 该幅值随求解状态自动调整（自动时间增量类控制），读取阶段
// value() 返回初值；上下限供求解阶段的状态推进逻辑使用。
class SolutionDependentAmplitude : public Amplitude {
public:
    explicit SolutionDependentAmplitude(std::string name) : Amplitude(std::move(name)) {}

    const char* definition() const override { return "SOLUTION DEPENDENT"; }

    // 单行数据的 3 个参数
    void setRange(double initialValue, double minValue, double maxValue);

    double initialValue() const { return initial_; }
    double minValue()     const { return min_; }
    double maxValue()     const { return max_; }

protected:
    double value(double time) const override;

private:
    double initial_ = 1.0;     // 初值
    double min_     = 0.1;     // 下限
    double max_     = 1000.0;  // 上限
};

} // namespace DGFEM


