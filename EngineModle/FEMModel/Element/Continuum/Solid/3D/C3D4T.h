#pragma once
#include "Solid3DElement.h"

namespace DGFEM {
// 三维温度-位移单元，热自由度与力学质量独立。
class C3D4T final : public Solid3DElement {
public:
    C3D4T(int id, const std::vector<int>& nodes);
    bool hasHeat() const override { return true; }
    ContactFace contactFace(const std::string& label) const override;
    double getTimeInc() const override;
    double rawTimeInc(const Step& step, const TimeControl& clock) const override;
    double getTimeInc(const Step& step, const TimeControl& clock, double* rawDt = nullptr) const override;
    void initializeIntegrationPoints(const Material& mat) override;
    void getIntForce(const Step& step, TimeControl* clock) const override;
    std::optional<std::array<std::array<double,3>,3>> globalStress(int point) const override;
    HeatTerms heatTerms() const override;
    std::array<double,8> heatLoad(const HeatLoad& load) const override;
    std::vector<double> massTerms() const override;
};
} // namespace DGFEM
