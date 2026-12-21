#pragma once

#include "Amplitude.h"

#include <memory>
#include <string>

namespace DGFEM {

// 按 *AMPLITUDE 的 DEFINITION 字符串创建对应派生类（大写不敏感）。
// 支持的 DEFINITION（Abaqus 2016 关键字手册 ch01abk10）：
//   TABULAR（默认/空）        数据行 (t, A) 点对，最多 4 对/行
//   EQUALLY SPACED            需 FIXED INTERVAL（+BEGIN）参数；数据行为幅值序列
//   SMOOTH STEP               数据行 (t, A) 点对；SMOOTH 参数见 SmoothStepAmplitude
//   PERIODIC                  傅里叶级数，参数与系数由数据行给出
//   MODULATED                 单行 a0, A, t0, ω0, φ0
//   DECAY                     单行 a0, A, t0, τ
//   SOLUTION DEPENDENT        单行 初值, 下限, 上限
// 不支持（返回 nullptr，由调用方告警）：BUBBLE / USER / ACTUATOR / 未知串
// fixedInterval / begin / smooth 仅对应定义类型使用，其余忽略。
std::unique_ptr<Amplitude> createAmplitude(const std::string& definition,
                                           std::string name,
                                           double fixedInterval = 0.0,
                                           double begin = 0.0,
                                           double smooth = 0.25);

} // namespace DGFEM


