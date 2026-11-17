#include "S4R.h"

#include "../../../../../Core/Material.h"
#include "../../../../../Core/Node.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace DGFEM {

namespace {
// 中面映射 |dX/dxi x dX/deta|：壳面积分的雅可比（面度量）
double surfaceJacobianDet(double xi, double eta, const double* coords) {
    // 双线性形函数对自然坐标的导数（解析式）
    const double dN_dxi[4]  = {-0.25 * (1.0 - eta),  0.25 * (1.0 - eta),
                                0.25 * (1.0 + eta), -0.25 * (1.0 + eta)};
    const double dN_deta[4] = {-0.25 * (1.0 - xi), -0.25 * (1.0 + xi),
                                0.25 * (1.0 + xi),  0.25 * (1.0 - xi)};
    double dx_xi = 0, dx_eta = 0, dy_xi = 0, dy_eta = 0, dz_xi = 0, dz_eta = 0;
    for (int a = 0; a < 4; ++a) {
        const double x = coords[3 * a + 0], y = coords[3 * a + 1], z = coords[3 * a + 2];
        dx_xi   += dN_dxi[a] * x;  dx_eta  += dN_deta[a] * x;
        dy_xi   += dN_dxi[a] * y;  dy_eta  += dN_deta[a] * y;
        dz_xi   += dN_dxi[a] * z;  dz_eta  += dN_deta[a] * z;
    }
    // 叉积分量
    const double cx = dy_xi * dz_eta - dz_xi * dy_eta;
    const double cy = dz_xi * dx_eta - dx_xi * dz_eta;
    const double cz = dx_xi * dy_eta - dy_xi * dx_eta;
    return std::sqrt(cx * cx + cy * cy + cz * cz);
}
} // namespace

S4R::S4R(int id, const std::vector<int>& nodeIds, std::string type, bool reduced)
    : ShellElement(id, std::move(type), nodeIds),
      reduced_(reduced), numGauss_(reduced ? kNumGaussReduced : kNumGaussFull) {
    if (nodeIds.size() != static_cast<size_t>(kNumNodes))
        throw std::invalid_argument("S4R requires exactly 4 nodes");
}

std::array<double, S4R::kNumNodes> S4R::shape(double xi, double eta) {
    return {{
        0.25 * (1.0 - xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 + eta),
        0.25 * (1.0 - xi) * (1.0 + eta)
    }};
}

double S4R::hourglassStiffness(double youngModulus, double thickness) const {
    // 四节点壳沙漏模式刚度量级 k ~ E * t / 8
    return 0.125 * youngModulus * thickness;
}

double S4R::characteristicLength(const double* coords) const {
    return std::sqrt(std::abs(surfaceArea(coords)));
}

void S4R::lumpedMass(double density, double thickness,
                     const double* coords, double* out) const {
    const double m = density * thickness * std::abs(surfaceArea(coords)) / kNumNodes;
    for (int a = 0; a < kNumNodes; ++a) out[a] = m;
}

void S4R::initializeIntegrationPoints(const Material& mat) {
    const int nh = mat.historySize();
    const size_t ng = static_cast<size_t>(numGauss_);
    for (auto& field : strain_) field.assign(ng, 0.0);
    for (auto& field : stress_) field.assign(ng, 0.0);
    history_.assign(ng * static_cast<size_t>(nh), 0.0);
    states_.assign(ng, MaterialPointState{});

    // ---- 高斯方案：缩减 1 点(0,0,w=4) / 全积分 2x2(±1/√3, w=1) ----
    struct GaussSpec { double xi, eta, w; };
    GaussSpec gauss[kNumGaussFull];
    int npts = 0;
    if (reduced_) {
        gauss[npts++] = {reducedGaussPoint()[0], reducedGaussPoint()[1],
                         reducedGaussWeight()};
    } else {
        const double g = 1.0 / std::sqrt(3.0);
        for (int j = 0; j < 2; ++j)
            for (int i = 0; i < 2; ++i)
                gauss[npts++] = {i ? g : -g, j ? g : -g, 1.0};
    }

    // 节点坐标（拓扑未绑定时跳过几何量填充，保持 0）
    std::vector<double> coords;
    const bool geomOk = topologyBound();
    if (geomOk) {
        coords.resize(static_cast<size_t>(3 * kNumNodes));
        for (int a = 0; a < kNumNodes; ++a) {
            const Node* nd = node(a);
            coords[3 * a + 0] = nd->x();
            coords[3 * a + 1] = nd->y();
            coords[3 * a + 2] = nd->z();
        }
    }

    std::vector<MaterialPointState*> ptrs;
    ptrs.reserve(ng);
    for (size_t g = 0; g < ng; ++g) {
        double* sc[MaterialPointState::kNumStrainComps];
        double* st[MaterialPointState::kNumStressComps];
        for (int c = 0; c < MaterialPointState::kNumStrainComps; ++c)
            sc[c] = &strain_[static_cast<size_t>(c)][g];
        for (int c = 0; c < MaterialPointState::kNumStressComps; ++c)
            st[c] = &stress_[static_cast<size_t>(c)][g];
        double* h = nh > 0 ? &history_[g * static_cast<size_t>(nh)] : nullptr;

        MaterialPointState& s = states_[g];
        s.bind(sc, st, h, nh);
        s.setMaterial(&mat);
        s.setOwner(this, static_cast<int>(g));
        // 几何/积分信息写入积分点状态（任务要求）
        s.setNaturalCoords(gauss[g].xi, gauss[g].eta);
        s.setWeight(gauss[g].w);
        if (geomOk)
            s.setDetJ(surfaceJacobianDet(gauss[g].xi, gauss[g].eta, coords.data()));
        ptrs.push_back(&s);
    }
    setIntegrationPoints(std::move(ptrs));
}

} // namespace DGFEM
