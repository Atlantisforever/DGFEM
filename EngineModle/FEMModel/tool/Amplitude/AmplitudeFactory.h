#pragma once

#include "Amplitude.h"

#include <memory>
#include <string>

namespace DGFEM {

// 按 *AMPLITUDE 的 DEFINITION 字符串创建对应派生类（大写不敏感）。
// 未识别的 definition 返回 nullptr。
std::unique_ptr<Amplitude> createAmplitude(const std::string& definition,
                                           std::string name,
                                           double fixedInterval = 0.0,
                                           double begin = 0.0,
                                           double period = 0.0,
                                           double smooth = 0.25);

} // namespace DGFEM
