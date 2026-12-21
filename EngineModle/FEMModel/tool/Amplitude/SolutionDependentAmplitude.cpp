#include "SolutionDependentAmplitude.h"

namespace DGFEM {

void SolutionDependentAmplitude::setRange(double initialValue, double minValue, double maxValue) {
    initial_ = initialValue;
    min_     = minValue;
    max_     = maxValue;
}

double SolutionDependentAmplitude::value(double) const {
    // 读取阶段返回初值；随解状态调整的逻辑由求解阶段实现
    return initial_;
}

} // namespace DGFEM


