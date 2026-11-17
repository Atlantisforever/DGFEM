#include "Q4.h"

#include "../../../../Core/Material.h"
#include "../../../../Core/Node.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace DGFEM {

Q4::Q4(int id, const std::vector<int>& nodeIds, std::string type)
    : Element(id, std::move(type), nodeIds) {
    if (nodeIds.size() != static_cast<size_t>(kNumNodes))
        throw std::invalid_argument("Q4 requires exactly 4 nodes");
}

std::array<double, Q4::kNumNodes> Q4::shape(double xi, double eta) {
    return {
        0.25 * (1.0 - xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 + eta),
        0.25 * (1.0 - xi) * (1.0 + eta)
    };
}

std::array<std::array<double, Q4::kDim>, Q4::kNumNodes>
Q4::dShape(double xi, double eta) {
    return {{
        {{ -0.25 * (1.0 - eta), -0.25 * (1.0 - xi) }},
        {{  0.25 * (1.0 - eta), -0.25 * (1.0 + xi) }},
        {{  0.25 * (1.0 + eta),  0.25 * (1.0 + xi) }},
        {{ -0.25 * (1.0 + eta),  0.25 * (1.0 - xi) }}
    }};
}

const std::array<std::array<double, Q4::kDim>, Q4::kNumGauss>& Q4::gaussPoints() {
    static const std::array<std::array<double, kDim>, kNumGauss> pts = [] {
        const double g = 1.0 / std::sqrt(3.0);
        return std::array<std::array<double, kDim>, kNumGauss>{{
            {{-g, -g}}, {{ g, -g}}, {{ g, g}}, {{-g, g}}
        }};
    }();
    return pts;
}

const std::array<double, Q4::kNumGauss>& Q4::gaussWeights() {
    static const std::array<double, kNumGauss> w = {{1.0, 1.0, 1.0, 1.0}};
    return w;
}

Q4::Jacobian Q4::jacobian(double xi, double eta, const double* coords) {
    const auto dN = dShape(xi, eta);
    Jacobian jac;
    for (int a = 0; a < kNumNodes; ++a) {
        const double x = coords[3 * a + 0];
        const double y = coords[3 * a + 1];
        jac.J[0][0] += dN[a][0] * x;
        jac.J[0][1] += dN[a][0] * y;
        jac.J[1][0] += dN[a][1] * x;
        jac.J[1][1] += dN[a][1] * y;
    }
    jac.det = jac.J[0][0] * jac.J[1][1] - jac.J[0][1] * jac.J[1][0];
    return jac;
}

std::array<std::array<double, 2 * Q4::kNumNodes>, 3>
Q4::bMatrix(double xi, double eta, const double* coords) {
    const Jacobian jac = jacobian(xi, eta, coords);
    if (std::abs(jac.det) < 1e-14) throw std::runtime_error("Q4: singular jacobian");
    const double inv = 1.0 / jac.det;
    const double i11 =  jac.J[1][1] * inv, i12 = -jac.J[0][1] * inv;
    const double i21 = -jac.J[1][0] * inv, i22 =  jac.J[0][0] * inv;
    const auto dN = dShape(xi, eta);
    std::array<std::array<double, 2 * kNumNodes>, 3> B{};
    for (int a = 0; a < kNumNodes; ++a) {
        const double dNdx = i11 * dN[a][0] + i21 * dN[a][1];
        const double dNdy = i12 * dN[a][0] + i22 * dN[a][1];
        B[0][2 * a]     = dNdx;
        B[1][2 * a + 1] = dNdy;
        B[2][2 * a]     = dNdy;
        B[2][2 * a + 1] = dNdx;
    }
    return B;
}

double Q4::area(const double* coords) const {
    double a = 0.0;
    const auto& w = gaussWeights();
    const auto& gp = gaussPoints();
    for (int g = 0; g < kNumGauss; ++g)
        a += w[g] * jacobian(gp[g][0], gp[g][1], coords).det;
    return a;
}

double Q4::characteristicLength(const double* coords) const {
    return std::sqrt(std::abs(area(coords)));
}

void Q4::lumpedMass(double density, double thickness,
                    const double* coords, double* out) const {
    const double m = density * thickness * std::abs(area(coords)) / kNumNodes;
    for (int a = 0; a < kNumNodes; ++a) out[a] = m;
}

void Q4::initializeIntegrationPoints(const Material& mat) {
    const int nh = mat.historySize();
    for (auto& field : strain_) field.assign(kNumGauss, 0.0);
    for (auto& field : stress_) field.assign(kNumGauss, 0.0);
    history_.assign(static_cast<size_t>(kNumGauss) * static_cast<size_t>(nh), 0.0);
    states_.assign(kNumGauss, MaterialPointState{});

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

    const auto& gp = gaussPoints();
    const auto& gw = gaussWeights();
    std::vector<MaterialPointState*> ptrs;
    ptrs.reserve(kNumGauss);
    for (int g = 0; g < kNumGauss; ++g) {
        double* sc[MaterialPointState::kNumStrainComps];
        double* st[MaterialPointState::kNumStressComps];
        for (int c = 0; c < MaterialPointState::kNumStrainComps; ++c)
            sc[c] = &strain_[static_cast<size_t>(c)][static_cast<size_t>(g)];
        for (int c = 0; c < MaterialPointState::kNumStressComps; ++c)
            st[c] = &stress_[static_cast<size_t>(c)][static_cast<size_t>(g)];
        double* h = nh > 0 ? &history_[static_cast<size_t>(g) * static_cast<size_t>(nh)] : nullptr;

        MaterialPointState& s = states_[static_cast<size_t>(g)];
        s.bind(sc, st, h, nh);
        s.setMaterial(&mat);
        s.setOwner(this, g);
        // 几何/积分信息写入积分点状态（任务要求）
        s.setNaturalCoords(gp[static_cast<size_t>(g)][0], gp[static_cast<size_t>(g)][1]);
        s.setWeight(gw[static_cast<size_t>(g)]);
        if (geomOk)
            s.setDetJ(jacobian(gp[static_cast<size_t>(g)][0],
                               gp[static_cast<size_t>(g)][1],
                               coords.data()).det);
        ptrs.push_back(&s);
    }
    setIntegrationPoints(std::move(ptrs));
}

} // namespace DGFEM
