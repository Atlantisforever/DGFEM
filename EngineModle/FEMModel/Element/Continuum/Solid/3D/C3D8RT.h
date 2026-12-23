#pragma once
#include "C3D8R.h"

namespace DGFEM {
// 三维温度-位移单元，热自由度与力学质量独立。
class C3D8RT final : public C3D8R {
public:
    C3D8RT(int id, const std::vector<int>& nodes);
    bool hasHeat() const override { return true; }
    using C3D8R::getTimeInc;
    double rawTimeInc(const Step& step, const TimeControl& clock) const override;
    double getTimeInc(const Step& step, const TimeControl& clock, double* rawDt = nullptr) const override;
    ContactFace contactFace(const std::string& label) const override;
    HeatTerms heatTerms() const override;
    std::array<double,8> heatLoad(const HeatLoad& load) const override;
private:
    bool incrementalModes() const override { return true; }
    double hourglassStiffness(const Geometry& geom, const Material& material) const override;
    double viscLength(const Geometry& geom) const override;
    void relaxModes(const MaterialPointKinematics& kin,
                    std::array<std::array<double,3>,4>& ampl) const override;
    // 空间模态力及其松弛分支。分别保留增量起点和试算值，避免同一步重复累加。
    mutable std::array<std::array<double,3>,4> force_{}, nextForce_{};
    mutable std::array<std::array<double,3>,4> relax_{}, nextRelax_{};
    mutable double hgTime_ = 0.; // 上一次评估的累计时刻
};
} // namespace DGFEM
