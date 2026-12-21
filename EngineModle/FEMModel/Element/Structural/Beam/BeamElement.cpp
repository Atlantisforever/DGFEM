#include "BeamElement.h"

#include <cmath>

namespace DGFEM {

BeamElement::BeamElement(int id, std::string type, const std::vector<int>& nodeIds,
                         int vtkType, int numGaussPoints)
    : Element(id, std::move(type), nodeIds, 1, Category::Beam, vtkType,
              numGaussPoints) {}

void BeamElement::initializeIntegrationPoints(const Material& mat) {
    allocateIntegrationPoints(mat);
}

double BeamElement::characteristicLength(const double* coords) const {
    if (!coords || numNodes() < 2) return 0.0;
    const double dx = coords[3] - coords[0];
    const double dy = coords[4] - coords[1];
    const double dz = coords[5] - coords[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

} // namespace DGFEM


