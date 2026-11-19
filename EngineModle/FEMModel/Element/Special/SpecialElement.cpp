#include "SpecialElement.h"

#include <cmath>

namespace DGFEM {

SpecialElement::SpecialElement(int id, std::string type,
                               const std::vector<int>& nodeIds,
                               Category category, int vtkType)
    : Element(id, std::move(type), nodeIds, 1, category, vtkType, 1) {}

void SpecialElement::initializeIntegrationPoints(const Material& mat) {
    allocateIntegrationPoints(mat);
}

double SpecialElement::characteristicLength(const double* coords) const {
    if (!coords || numNodes() < 2) return 0.0;
    const double dx = coords[3] - coords[0];
    const double dy = coords[4] - coords[1];
    const double dz = coords[5] - coords[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

} // namespace DGFEM


