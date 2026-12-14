#include "GenericElement.h"

#include "../../../../Core/Material.h"
#include "../../../../Core/Node.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace DGFEM {

GenericElement::GenericElement(int id, std::string type,
                               const std::vector<int>& nodeIds,
                               int dimension, Category category, int vtkType, int numGauss, bool reduced)
    : Element(id, std::move(type), nodeIds,
              dimension, category, vtkType, numGauss > 0 ? numGauss : 1, reduced) {}

double GenericElement::approximateArea(const double* coords) const {
    const int n = numNodes();
    if (n < 3) return 0.0;

    // 选取投影平面：找坐标跨度最大的两个轴
    double span[3] = {0.0, 0.0, 0.0};
    double lo[3] = {coords[0], coords[1], coords[2]};
    double hi[3] = {coords[0], coords[1], coords[2]};
    for (int a = 0; a < n; ++a) {
        for (int c = 0; c < 3; ++c) {
            const double v = coords[3 * a + c];
            lo[c] = std::min(lo[c], v);
            hi[c] = std::max(hi[c], v);
        }
    }
    int p = 0, q = 1;
    for (int c = 0; c < 3; ++c) span[c] = hi[c] - lo[c];
    if (span[1] > span[0]) { p = 1; q = 0; }
    if (span[2] > std::max(span[p], span[q])) {
        if (span[2] > span[p]) { q = p; p = 2; }
        else q = 2;
    }

    // 多边形 shoelace（投影到 p-q 平面）
    double twiceArea = 0.0;
    for (int a = 0; a < n; ++a) {
        const int b = (a + 1) % n;
        const double xp = coords[3 * a + p], yp = coords[3 * a + q];
        const double xq = coords[3 * b + p], yq = coords[3 * b + q];
        twiceArea += xp * yq - xq * yp;
    }
    return std::fabs(twiceArea) * 0.5;
}

double GenericElement::characteristicLength(const double* coords) const {
    if (dimension_ <= 1) {
        // 杆梁：取节点间最长边
        double len = 0.0;
        const int n = numNodes();
        for (int a = 0; a < n; ++a) {
            for (int b = a + 1; b < n; ++b) {
                double d2 = 0.0;
                for (int c = 0; c < 3; ++c) {
                    const double dv = coords[3 * a + c] - coords[3 * b + c];
                    d2 += dv * dv;
                }
                len = std::max(len, std::sqrt(d2));
            }
        }
        return len;
    }
    if (dimension_ == 2) return std::sqrt(approximateArea(coords));

    // 3D：包围盒最大跨度
    double span = 0.0;
    const int n = numNodes();
    for (int c = 0; c < 3; ++c) {
        double lo = coords[c], hi = coords[c];
        for (int a = 0; a < n; ++a) {
            const double v = coords[3 * a + c];
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
        span = std::max(span, hi - lo);
    }
    return span;
}

void GenericElement::initializeIntegrationPoints(const Material& mat) {
    std::vector<MaterialPointState*>& ips = allocateIntegrationPoints(mat);

    // 节点坐标（拓扑未绑定时跳过几何量填充，保持 0）
    const int nn = numNodes();
    std::vector<double> coords;
    const bool geomOk = topologyBound();
    if (geomOk) {
        coords.resize(static_cast<size_t>(3 * nn));
        for (int a = 0; a < nn; ++a) {
            const Node* nd = node(a);
            if (!nd) {
                return;
            }
            coords[3 * a + 0] = nd->x();
            coords[3 * a + 1] = nd->y();
            coords[3 * a + 2] = nd->z();
        }
    }

    for (int g = 0; g < numGaussPoints(); ++g) {
        MaterialPointState& s = *ips[static_cast<size_t>(g)];
        // 几何占位值。质量和内力装配需要由具体单元实现等参映射与积分。
        // 这里将近似面积或体积均摊到各点，权重取 1。
        s.setWeight(1.0);
        if (geomOk) {
            double measure = 0.0;
            if (dimension_ == 2)      measure = approximateArea(coords.data());
            else if (dimension_ == 3) measure = std::pow(characteristicLength(coords.data()), 3);
            else                      measure = characteristicLength(coords.data());
            s.setDetJ(measure / numGaussPoints());
        }
    }
}

} // namespace DGFEM


