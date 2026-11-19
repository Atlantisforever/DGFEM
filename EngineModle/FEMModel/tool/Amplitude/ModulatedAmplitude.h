#pragma once

#include "Amplitude.h"

namespace DGFEM {

// DEFINITION=MODULATED：调制幅值曲线（Abaqus 2016 关键字手册 ch01abk10）
//
// 单行数据（5 个值）：
//   a0, A, t0, ω0, φ0
//
// 公式：
//   s(t) = a0 + A·cos(ω0·(t − t0) + φ0)
class ModulatedAmplitude : public Amplitude {
public:
    explicit ModulatedAmplitude(std::string name) : Amplitude(std::move(name)) {}

    const char* definition() const override { return "MODULATED"; }

    // 单行数据的 5 个参数
    void setParameters(double a0, double amplitude, double t0, double omega0, double phase);

    double a0()      const { return a0_; }
    double amp()     const { return amp_; }
    double t0()      const { return t0_; }
    double omega0()  const { return omega0_; }
    double phase()   const { return phase_; }

protected:
    double value(double time) const override;

private:
    double a0_     = 0.0;   // 常数项
    double amp_    = 0.0;   // 调制幅值 A
    double t0_     = 0.0;   // 起始时间
    double omega0_ = 0.0;   // 调制圆频率（rad/time）
    double phase_  = 0.0;   // 初相位 φ0
};

} // namespace DGFEM


