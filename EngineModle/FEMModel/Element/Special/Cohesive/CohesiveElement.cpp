#include "CohesiveElement.h"
#include "../../../../../Core/Material.h"
#include <algorithm>
#include <cmath>
#include <utility>

namespace DGFEM {

CohesiveElement::CohesiveElement(int id, std::string type,
                                 const std::vector<int>& nodeIds,
                                 int dimension, int vtkType, int numGaussPoints)
    : Element(id, std::move(type), nodeIds, dimension, Category::Cohesive,
              vtkType, numGaussPoints) {}

void CohesiveElement::initializeIntegrationPoints(const Material& mat) {
    auto& points = allocateIntegrationPoints(mat);
    for (auto* point : points) {
        point->setWeight(1.0);
        point->setDetJ(1.0);
    }
}

double CohesiveElement::characteristicLength(const double* coords) const {
    if (!coords || numNodes() < 2) return 0.0;
    const int half = numNodes() / 2;
    double maxGap = 0.0;
    for (int i = 0; i < half; ++i) {
        const int j = i + half;
        double d2 = 0.0;
        for (int c = 0; c < 3; ++c) {
            const double d = coords[3 * j + c] - coords[3 * i + c];
            d2 += d * d;
        }
        maxGap = std::max(maxGap, std::sqrt(d2));
    }
    return maxGap;
}

} // namespace DGFEM


