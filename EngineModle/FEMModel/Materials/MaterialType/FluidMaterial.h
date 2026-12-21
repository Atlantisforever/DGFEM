#pragma once

#include "../../../Core/Material.h"

#include <string>
#include <vector>

namespace DGFEM {

class FluidMaterial final : public Material {
public:
    explicit FluidMaterial(std::string name);

    std::string kind() const override { return "FLUID"; }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                         MaterialPointState& state) const override;
    std::unique_ptr<MaterialPointState> createPointState() const override;

    void setEquationOfState(std::string type, std::vector<double> values);
    void setViscosity(std::string definition, std::vector<double> values);
    const std::string& equationOfStateType() const { return eosType_; }
    const std::vector<double>& equationOfStateValues() const { return eosValues_; }
    const std::string& viscosityDefinition() const { return viscosityDefinition_; }
    const std::vector<double>& viscosityValues() const { return viscosityValues_; }

private:
    std::string eosType_ = "IDEAL GAS";
    std::vector<double> eosValues_;
    std::string viscosityDefinition_ = "NEWTONIAN";
    std::vector<double> viscosityValues_;
};

} // namespace DGFEM
