#include "ShellElement.h"
#include "../../../FemModle.h"
#include "../../../../../Core/Part.h"
#include <algorithm>

#include "../../../../../Core/Section.h"
#include "../../../../../Core/MaterialPointState.h"
#include "../../../../../Core/Node.h"

#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace DGFEM {

ContactFace ShellElement::contactFace(const std::string& label) const {
    if ((label != "SPOS" && label != "SNEG") || (numNodes()!=3 && numNodes()!=4))
        return Element::contactFace(label);
    const Section* sec = section();
    if (!sec || sec->usesNodalThickness() || sec->composite())
        throw std::runtime_error("contact requires a uniform homogeneous shell section");
    ContactFace face;
    face.count = numNodes();
    face.side = label=="SPOS" ? 1 : -1;
    face.scale = sec->thickness();
    face.reach = (.5 - face.side*sec->offset())*face.scale;
    for (int i=0; i<face.count; ++i) face.nodes[i] = node(i);
    return face;
}


double ShellElement::shellTimeInc(double dt, double* rawDt) const {
    constexpr double alpha = 0.5; // P36 试验值，设为 0 可取消补偿。放大后不保证稳定。
    if (rawDt) *rawDt = dt;
    if (level() == 0 || !parentId()) return dt;
    const auto count = nodes().size();
    if (count != 3 && count != 4) return dt;
    if (!part() || !part()->model()) throw std::logic_error("missing adaptive shell model");
    const auto& kids = part()->model()->elemById(parentId()).childIds();
    if (kids.size() != 4 || std::find(kids.begin(), kids.end(), 0) != kids.end() ||
        std::find(kids.begin(), kids.end(), globalElementId()) == kids.end())
        return dt;
    return dt * std::exp2(alpha * level());
}

ShellElement::ShellElement(int id, std::string type, const std::vector<int>& nodeIds,
                           int vtkType, int numGaussPoints, bool reducedIntegration)
    : GenericElement(id, std::move(type), nodeIds,
                     /*dimension=*/2, Category::Shell, vtkType, numGaussPoints) {
    if (reducedIntegration) {
        // GenericElement has no reduced-integration flag in its constructor.
        // Keep the shell-specific scheme metadata in the Element base.
        reducedIntegration_ = true;
    }
}

void ShellElement::initializeIntegrationPoints(const Material& mat) {
    GenericElement::initializeIntegrationPoints(mat);

    const auto setPoint = [this](int index, double xi, double eta, double weight) {
        MaterialPointState* point = integrationPoint(index);
        if (!point) return;
        point->setNaturalCoords(xi, eta);
        point->setWeight(weight);
    };

    if (numNodes() == 3 && numGaussPoints() == 1) {
        setPoint(0, 1.0 / 3.0, 1.0 / 3.0, 0.5);
    } else if (numNodes() == 6 && numGaussPoints() == 3) {
        setPoint(0, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0);
        setPoint(1, 2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0);
        setPoint(2, 1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0);
    } else if ((numNodes() == 4 || numNodes() == 8) && numGaussPoints() == 1) {
        setPoint(0, 0.0, 0.0, 4.0);
    } else if ((numNodes() == 4 || numNodes() == 8) && numGaussPoints() == 4) {
        const double g = 1.0 / std::sqrt(3.0);
        setPoint(0, -g, -g, 1.0);
        setPoint(1,  g, -g, 1.0);
        setPoint(2,  g,  g, 1.0);
        setPoint(3, -g,  g, 1.0);
    }
}

double ShellElement::surfaceArea(const double* coords) const {
    const int n = numNodes();
    if (n < 3 || !coords) return 0.0;

    // 质心
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int a = 0; a < n; ++a) {
        cx += coords[3 * a + 0];
        cy += coords[3 * a + 1];
        cz += coords[3 * a + 2];
    }
    cx /= n; cy /= n; cz /= n;

    // 以质心为扇心做三角剖分，面积向量累加后取模（对翘曲面稳定）
    double nx = 0.0, ny = 0.0, nz = 0.0;
    for (int a = 0; a < n; ++a) {
        const int b = (a + 1) % n;
        const double ax = coords[3 * a + 0] - cx;
        const double ay = coords[3 * a + 1] - cy;
        const double az = coords[3 * a + 2] - cz;
        const double bx = coords[3 * b + 0] - cx;
        const double by = coords[3 * b + 1] - cy;
        const double bz = coords[3 * b + 2] - cz;
        nx += ay * bz - az * by;
        ny += az * bx - ax * bz;
        nz += ax * by - ay * bx;
    }
    return 0.5 * std::sqrt(nx * nx + ny * ny + nz * nz);
}

double ShellElement::sectionThickness() const {
    const double center = numNodes() == 3 || numNodes() == 6 ? 1.0 / 3.0 : 0.0;
    return thicknessAt(center, center);
}

double ShellElement::thicknessAt(double xi, double eta) const {
    const Section* sec = section();
    if (!sec || sec->integrationPointsThroughThickness() <= 0) return 1.0;
    if (!sec->usesNodalThickness()) return sec->thickness();
    if (!topologyBound())
        throw std::logic_error("Cannot interpolate shell thickness before topology binding");

    std::vector<double> shape(static_cast<std::size_t>(numNodes()), 0.0);
    if (numNodes() == 3) {
        shape = {1.0 - xi - eta, xi, eta};
    } else if (numNodes() == 6) {
        const double l1 = 1.0 - xi - eta;
        const double l2 = xi;
        const double l3 = eta;
        shape = {l1 * (2.0 * l1 - 1.0),
                 l2 * (2.0 * l2 - 1.0),
                 l3 * (2.0 * l3 - 1.0),
                 4.0 * l1 * l2,
                 4.0 * l2 * l3,
                 4.0 * l3 * l1};
    } else if (numNodes() == 4) {
        shape = {0.25 * (1.0 - xi) * (1.0 - eta),
                 0.25 * (1.0 + xi) * (1.0 - eta),
                 0.25 * (1.0 + xi) * (1.0 + eta),
                 0.25 * (1.0 - xi) * (1.0 + eta)};
    } else if (numNodes() == 8) {
        shape = {
            -0.25 * (1.0 - xi) * (1.0 - eta) * (1.0 + xi + eta),
            -0.25 * (1.0 + xi) * (1.0 - eta) * (1.0 - xi + eta),
            -0.25 * (1.0 + xi) * (1.0 + eta) * (1.0 - xi - eta),
            -0.25 * (1.0 - xi) * (1.0 + eta) * (1.0 + xi - eta),
            0.5 * (1.0 - xi * xi) * (1.0 - eta),
            0.5 * (1.0 + xi) * (1.0 - eta * eta),
            0.5 * (1.0 - xi * xi) * (1.0 + eta),
            0.5 * (1.0 - xi) * (1.0 - eta * eta)};
    } else {
        throw std::logic_error("NODAL THICKNESS interpolation is unsupported for shell type " +
                               type());
    }

    double thickness = 0.0;
    for (int a = 0; a < numNodes(); ++a) {
        const Node* nd = node(a);
        const auto nodalValue = nd ? nd->nodalThickness() : std::nullopt;
        if (!nodalValue)
            throw std::logic_error("NODAL THICKNESS is missing at node " +
                                   std::to_string(nodeId(a)) + " of shell element " +
                                   std::to_string(getId()));
        thickness += shape[static_cast<std::size_t>(a)] * *nodalValue;
    }
    if (!std::isfinite(thickness) || thickness <= 0.0)
        throw std::domain_error("Interpolated shell thickness is not positive and finite for element " +
                                std::to_string(getId()));
    return thickness;
}

double ShellElement::thicknessAtIntegrationPoint(int gaussPointIndex) const {
    const MaterialPointState* point = integrationPoint(gaussPointIndex);
    if (!point)
        throw std::out_of_range("Shell integration-point index is out of range");
    const auto& natural = point->naturalCoords();
    return thicknessAt(natural[0], natural[1]);
}

std::vector<double> ShellElement::layerThicknessesAtIntegrationPoint(int gaussPointIndex) const {
    const double totalThk = thicknessAtIntegrationPoint(gaussPointIndex);
    const Section* sec = section();
    if (!sec) return {totalThk};
    return sec->layerThicknessesForTotal(totalThk);
}

} // namespace DGFEM


