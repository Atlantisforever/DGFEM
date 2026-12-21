#pragma once

#include "Amplitude.h"

namespace DGFEM {

// DEFINITION=DECAY：指数衰减幅值曲线（Abaqus 2016 关键字手册 ch01abk10）
//
// 单行数据（4 个值）：
//   a0（常数项）、A（指数函数系数）、t0（起始时间）、τ（衰减时间）
//
// 公式：
//   t <  t0 : s = a0
//   t >= t0 : s = a0 + A·(1 − e^(−(t − t0)/τ))
class DecayAmplitude : public Amplitude {
public:
    explicit DecayAmplitude(std::string name) : Amplitude(std::move(name)) {}

    const char* definition() const override { return "DECAY"; }

    // 单行数据的 4 个参数
    void setParameters(double a0, double amplitude, double t0, double decayTime);

    double a0()        const { return a0_; }
    double amp()       const { return amp_; }
    double t0()        const { return t0_; }
    double decayTime() const { return tau_; }

protected:
    double value(double time) const override;

private:
    double a0_  = 0.0;   // 常数项
    double amp_ = 0.0;   // 指数函数系数 A
    double t0_  = 0.0;   // 起始时间
    double tau_ = 0.0;   // 衰减时间 τ
};

} // namespace DGFEM


