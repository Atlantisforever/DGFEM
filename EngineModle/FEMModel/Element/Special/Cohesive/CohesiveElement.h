#pragma once

#include "../../../../../Core/Element.h"

namespace DGFEM {

// Dedicated Abaqus cohesive-element family (COH2D*, COH3D*).
// It is intentionally a data-free Element specialization: shared topology,
// ownership, and integration-point storage remain in Element.
class CohesiveElement : public Element {
public:
    CohesiveElement(int id, std::string type, const std::vector<int>& nodeIds,
                    int dimension, int vtkType, int numGaussPoints);
    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    void ComputeMass() const override { rejectMass(); }
};

} // namespace DGFEM


