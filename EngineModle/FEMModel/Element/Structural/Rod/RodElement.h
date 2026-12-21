#pragma once

#include "../../../Core/Element.h"

namespace DGFEM {

class RodElement : public Element {
public:
    RodElement(int id, std::string type, const std::vector<int>& n, int dim, int vtk, int gauss)
        : Element(id, std::move(type), n, dim, Category::Structural, vtk, gauss) {}

    void initializeIntegrationPoints(const Material& m) override;
    double characteristicLength(const double* c) const override;
    void ComputeMass() const override { rejectMass(); }
};

} // namespace DGFEM

