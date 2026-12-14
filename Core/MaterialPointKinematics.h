#pragma once

#include <array>

namespace DGFEM {

// 单元传给材料的本次积分点运动学和时间。材料历史由积分点状态持有。
struct MaterialPointKinematics {
    std::array<double, 3> strain{}; // 现有平面应力本构使用的总对数应变 [ε11, ε22, 2ε12]
    // 三维几何分量顺序为 [11, 22, 33, 12, 13, 23]，剪切采用工程分量。
    // 第 3 方向取局部法向，平面应力材料按其约束闭合物理厚度响应。
    std::array<double, 6> strainIncrement{}; // 应变率的半步积分
    std::array<double, 6> strainRate{}; // 由半步速度梯度求得，分量随对应的局部基输运到步末
    std::array<std::array<double, 3>, 3> deformationGradient{}; // 参考基到步末基的三维层面映射
    std::array<std::array<double, 3>, 3> velocityGradient{}; // 半步三维速度梯度 [分量][求导方向]
    // 壳层面内极分解旋转差，分别将步初与半步张量输运到步末切向基。
    double planeRot = 0.0;
    double midPlaneRot = 0.0;
    double dt = 0.0;        // 本次实际跨过的增量，步初评估取 0
    double stepTime = 0.0;  // 本次评估的步内时刻
    double totalTime = 0.0; // 本次评估的分析累计时刻
    bool nlgeom = false;    // 分析步的几何非线性开关
};

} // namespace DGFEM
