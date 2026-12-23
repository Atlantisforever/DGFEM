#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace DGFEM {

// 单元传给材料的本次积分点运动学和时间。材料历史由积分点状态持有。
struct MaterialPointKinematics {
    bool coupled = false; // 温度场与三维应力在同一增量计算
    double volRatio = 1.; // 当前积分体积 / 参考体积，用于输运耗散能密度
    bool endGrad = false; // 一阶实体使用步末构形的速度梯度
    double oldTemp = 0., newTemp = 0.; // 已接受和试算的积分点温度
    std::array<double, 3> strain{}; // 壳面空间对数应变，保留原总量接口 [11, 22, 2×12]
    // 三维几何分量顺序为 [11, 22, 33, 12, 13, 23]，剪切采用工程分量。
    // 第 3 方向取局部法向，平面应力材料按其约束闭合物理厚度响应。
    std::array<double, 6> strainIncrement{}; // 应变率的半步积分
    std::array<double, 6> strainRate{}; // 半步基下的 D，率式材料负责输运到步末
    std::array<std::array<double, 3>, 3> deformationGradient{}; // 参考基到步末基的三维层面映射
    std::array<std::array<double, 3>, 3> velocityGradient{}; // 半步三维速度梯度 [分量][求导方向]
    // 壳层面内极分解旋转差，分别将步初与半步张量输运到步末切向基。
    double planeRot = 0.0;
    double midPlaneRot = 0.0;
    double dt = 0.0;        // 本次实际跨过的增量，步初评估取 0
    double stepTime = 0.0;  // 本次评估的步内时刻
    double totalTime = 0.0; // 本次评估的分析累计时刻
    bool nlgeom = false;    // 分析步的几何非线性开关

    // 壳面总量均按 [11, 22, 2×12] 存储。物理厚度伸长由材料平面应力条件确定。
    std::array<double, 3> green{};   // 参考切向基下的 Green–Lagrange 应变
    std::array<double, 3> biot{};    // 参考切向基下的右伸长 U − I
    std::array<double, 3> almansi{}; // 步末切向基下的 Euler–Almansi 应变

    // 在每层、每个材料子步填好 F、L 和 dt 后调用。只提取切向映射，避免横剪混入膜应变。
    void setShell(const std::array<double,3>& logStr) {
        const auto& f = deformationGradient;
        const auto& l = velocityGradient;
        double det, trace; // 面积比与右伸长的迹
        double c11, c22, c12; // 面内 C = Fᵀ F
        double b11, b22, b12; // 面内 B = F Fᵀ
        double inv; // det(B) 的倒数

        det = f[0][0]*f[1][1] - f[0][1]*f[1][0];
        if (!(det > 0.) || !std::isfinite(det))
            throw std::runtime_error("invalid shell surface deformation gradient");
        c11 = f[0][0]*f[0][0] + f[1][0]*f[1][0];
        c22 = f[0][1]*f[0][1] + f[1][1]*f[1][1];
        c12 = f[0][0]*f[0][1] + f[1][0]*f[1][1];
        b11 = f[0][0]*f[0][0] + f[0][1]*f[0][1];
        b22 = f[1][0]*f[1][0] + f[1][1]*f[1][1];
        b12 = f[0][0]*f[1][0] + f[0][1]*f[1][1];
        trace = std::sqrt(c11 + c22 + 2.*det);
        inv = 1./(det*det);
        strain = logStr;
        green = {.5*(c11-1.), .5*(c22-1.), c12};
        biot = {(c11+det)/trace-1., (c22+det)/trace-1., 2.*c12/trace};
        almansi = {.5*(1.-b22*inv), .5*(1.-b11*inv), b12*inv};

        // D = sym(L)，工程剪切分量为两倍张量剪切。D dt 不等同于总对数应变之差。
        strainRate = {l[0][0], l[1][1], l[2][2], l[0][1]+l[1][0],
                      l[0][2]+l[2][0], l[1][2]+l[2][1]};
        for (std::size_t i = 0; i < strainRate.size(); ++i)
            strainIncrement[i] = dt * strainRate[i];
    }
};

} // namespace DGFEM
