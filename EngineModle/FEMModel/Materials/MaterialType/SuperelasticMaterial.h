#pragma once

#include "../../../Core/Material.h"

#include <optional>
#include <string>

namespace DGFEM {

// Abaqus *SUPERELASTIC input parameters.
// This type currently represents parsed data only; the constitutive integration
// algorithm is not implemented yet.
struct SuperelasticParameters {
    double martensiteYoung = 0.0;
    double martensitePoisson = 0.0;
    double uniaxialTransformationStrain = 0.0;
    double tensileLoadingStartStress = 0.0;
    double tensileLoadingEndStress = 0.0;
    double tensileUnloadingStartStress = 0.0;
    double tensileUnloadingEndStress = 0.0;
    double compressionLoadingStartStress = 0.0;
    double referenceTemperature = 0.0;
    double loadingStressTemperatureSlope = 0.0;
    double unloadingStressTemperatureSlope = 0.0;

    // Abaqus NONASSOCIATED: if absent, use the uniaxial transformation strain.
    std::optional<double> volumetricTransformationStrain;

    // Shape-setting inputs are retained for future procedure support.
    std::optional<int> shapeSetFieldVariable;
    std::optional<double> shapeSetFieldTriggerValue;
};

class SuperelasticMaterial final : public Material {
public:
    SuperelasticMaterial(std::string name, SuperelasticParameters parameters);

    // 当前材料分类表示解析与参数保存完成；应力积分尚未实现。
    // 它本身不依赖热-结构耦合；结构 DOF 在既有通用布局中可用。
    std::string kind() const override { return "SUPERELASTIC (PARAMETERS ONLY)"; }
    const SuperelasticParameters& parameters() const noexcept { return parameters_; }
    double volumetricTransformationStrain() const noexcept {
        return parameters_.volumetricTransformationStrain.value_or(
            parameters_.uniaxialTransformationStrain);
    }

    int historySize() const override {
        return 1; // martensite fraction
    }
    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;
    std::unique_ptr<MaterialPointState> createPointState() const override;

private:
    SuperelasticParameters parameters_;
};

} // namespace DGFEM
