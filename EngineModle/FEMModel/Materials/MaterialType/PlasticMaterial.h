#pragma once

#include "../../../Core/Material.h"

namespace DGFEM {

// Abaqus *PLASTIC material shell for phase 3 model construction.
// Plastic evolution is intentionally deferred. The class preserves the
// material family and allocates a polymorphic integration-point state.
class PlasticMaterial : public Material {
public:
    explicit PlasticMaterial(std::string name);

    std::string kind() const override { return "PLASTIC"; }
    int historySize() const override { return 1; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
    std::unique_ptr<MaterialPointState> createPointState() const override;
};

} // namespace DGFEM


