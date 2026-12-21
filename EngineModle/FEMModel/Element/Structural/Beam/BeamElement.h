#pragma once

#include "../../../../Core/Element.h"

namespace DGFEM {

// Common polymorphic base for Abaqus beam families such as B21, B31 and B33.
class BeamElement : public Element {
public:
    BeamElement(int id, std::string type, const std::vector<int>& nodeIds,
                int vtkType, int numGaussPoints);
    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    void ComputeMass() const override { rejectMass(); }
};

} // namespace DGFEM


