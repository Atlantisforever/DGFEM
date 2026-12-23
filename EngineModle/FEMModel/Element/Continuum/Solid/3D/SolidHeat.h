#pragma once
#include "Core/Element.h"
#include "Core/Material.h"
#include "Core/Node.h"
#include "Core/Section.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DGFEM::SolidHeat {
inline double dot(const std::array<double,3>& a, const std::array<double,3>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

inline std::array<double,3> cross(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

inline void validate(const Element& elem, int count) {
    if (!elem.meshActive() || !elem.topologyBound() || elem.numNodes()!=count ||
        !elem.section() || !elem.section()->material())
        throw std::logic_error("unbound or inactive thermal solid");
    for (int a=0; a<count; ++a) {
        const Node* nd = elem.node(a);
        if (!nd || !nd->meshActive() || nd->solveDof(Node::kDofTemperature)<=0 ||
            !std::isfinite(nd->temp()) || !std::isfinite(nd->initTemp()))
            throw std::runtime_error("invalid temperature node");
    }
}

// grad 是当前体积平均梯度，vol 是当前体积。参考节点体积 refVol 用于集中热容量。
// shape 是材料积分点的形函数值。材料温度和 TEMP 在同一位置插值。
// 砖单元传入已投影的高阶模态矩阵，四面体无额外模态。
template<std::size_t N>
HeatTerms integrate(const Element& elem, const std::array<double,N>& refVol,
                    const std::array<double,N>& curVol, double vol,
                    const std::array<double,N>& shape,
                    const std::array<std::array<double,3>,N>& grad,
                    const std::array<std::array<double,N>,N>& modes, double length) {
    HeatTerms out;
    std::array<double,N> delta; // 相对首节点的温差，避免均温时相消误差
    std::array<double,3> slope{}; // 当前温度梯度
    double v0, t0, rho, cp, k; // 参考体积、初温、参考密度、比热、导热率
    double bound, row, entry; // 行和上界、当前行绝对和、导热矩阵分量
    const Material& mat = *elem.section()->material();
    v0 = t0 = 0.;
    for (std::size_t a=0; a<N; ++a) {
        const Node* nd = elem.node(static_cast<int>(a));
        v0 += refVol[a];
        t0 += refVol[a]*nd->initTemp();
        out.temp += shape[a]*nd->temp();
        delta[a] = nd->temp()-elem.node(0)->temp();
        for (int i=0; i<3; ++i) slope[i] += grad[a][i]*delta[a];
    }
    out.volume = vol;
    rho = mat.densityAt(t0/v0);
    cp = mat.heatCapAt(out.temp);
    k = mat.conductAt(out.temp);
    if (!(rho>0. && cp>0. && k>0.) || !std::isfinite(k))
        throw std::runtime_error("nonpositive or invalid thermal property");
    // 单元热扩散频率取 2α/L²。对流项的 1.01 系数由独立砖、四面体试验辨识。
    // 使用当前物理体积热容量，机械质量倍率不进入该估计。
    const double invCap = vol/(v0*rho*cp*length);
    out.diffRate = 2.*k*invCap/length;
    out.filmRate = 2.02*invCap;
    for (int i=0; i<3; ++i) out.flux[i] = -k*slope[i];

    // 单点实体按当前节点体积分配体热源，全部节点之和为 β·功率密度·V。
    const auto* point = elem.integrationPoint(0);
    if (point && mat.heat().inelasticHeatFraction) {
        const double source = *mat.heat().inelasticHeatFraction*point->plasticPower();
        for (std::size_t a=0; a<N; ++a) out.plastic[a] = curVol[a]*source;
    }

    // 对称导热矩阵的每对节点只交换一次热量，绝热边界下净功率为零。
    // Gershgorin 上界约束显式前向差分，时间步不使用力学质量缩放。
    bound = 0.;
    for (std::size_t a=0; a<N; ++a) {
        out.capacity[a] = rho*cp*refVol[a];
        row = 0.;
        for (std::size_t b=0; b<N; ++b) {
            entry = k*(vol*dot(grad[a],grad[b])+modes[a][b]);
            row += std::abs(entry);
            if (b>a) {
                const double flow = entry*(delta[b]-delta[a]);
                out.outflow[a] += flow;
                out.outflow[b] -= flow;
            }
        }
        if (!(out.capacity[a]>0.) || !std::isfinite(out.capacity[a]) ||
            !std::isfinite(row) || !std::isfinite(out.outflow[a]))
            throw std::runtime_error("invalid heat capacity or conductivity matrix");
        bound = std::max(bound,row/out.capacity[a]);
    }
    out.dt = 2./bound;
    if (!std::isfinite(out.dt) || out.dt<=0.) throw std::runtime_error("invalid heat time increment");
    return out;
}
} // namespace DGFEM::SolidHeat
