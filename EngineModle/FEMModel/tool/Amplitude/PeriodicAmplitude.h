#pragma once

#include "Amplitude.h"

#include <string>
#include <vector>

namespace DGFEM {

// DEFINITION=PERIODIC：傅里叶级数幅值曲线（Abaqus 2016 关键字手册 ch01abk10）
//
//   s(t) = a0 + Σ_{i=1..N} [ a_i·cos(i·ω0·(t−t0)) + b_i·sin(i·ω0·(t−t0)) ]
//
// 数据行（关键字手册规定，非 (time, amplitude) 点对！）：
//   第 1 行：N（谐波项数）、ω0（圆频率 rad/time）、t0（起始时间）、a0（常数项）
//   第 2 行起：a1, b1, a2, b2, ...（cos/sin 系数交替，共 2N 个，每行最多 8 个）
class PeriodicAmplitude : public Amplitude {
public:
    explicit PeriodicAmplitude(std::string name) : Amplitude(std::move(name)) {}

    const char* definition() const override { return "PERIODIC"; }

    // 第 1 行数据：傅里叶参数（N ≥ 1）
    void setFourier(int nTerms, double omega0, double t0, double a0);
    bool hasHeader() const { return nTerms_ > 0; }   // 首行是否已读入

    // 第 2 行起：第 i 组 (cos 系数 a_i, sin 系数 b_i)，按出现顺序累加
    void addCosSinPair(double a, double b);

    int    numTerms() const { return nTerms_; }
    double omega0()   const { return omega0_; }
    double t0()       const { return t0_; }
    double a0()       const { return a0_; }
    std::size_t numPairs() const { return cosCoef_.size(); }

protected:
    double value(double time) const override;

private:
    int    nTerms_  = 0;      // 谐波项数 N
    double omega0_  = 0.0;    // 圆频率 ω0（rad/time）
    double t0_      = 0.0;    // 起始时间
    double a0_      = 0.0;    // 常数项
    std::vector<double> cosCoef_;   // a_1 .. a_N
    std::vector<double> sinCoef_;   // b_1 .. b_N
};

} // namespace DGFEM


