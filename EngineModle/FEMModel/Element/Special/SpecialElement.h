#pragma once

#include "../../../../../Core/Element.h"

namespace DGFEM {

// Common base for non-continuum Abaqus elements used by the examples.
class SpecialElement : public Element {
public:
    SpecialElement(int id, std::string type, const std::vector<int>& nodeIds,
                   Category category, int vtkType);
    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    void ComputeMass() const override { rejectMass(); }
};

class ConnectorElement : public SpecialElement {
public:
    ConnectorElement(int id, const std::vector<int>& nodeIds)
        : SpecialElement(id, "CONN3D2", nodeIds, Category::Connector, nodeIds.size() == 1 ? 1 : 3) {}
};

class PointMassElement : public SpecialElement {
public:
    PointMassElement(int id, std::string type, const std::vector<int>& nodeIds)
        : SpecialElement(id, std::move(type), nodeIds, Category::Mass, 1) {}
};

} // namespace DGFEM


