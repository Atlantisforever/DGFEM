#pragma once

#include "Solid3DElement.h"

#include <array>
#include <memory>
#include <optional>
#include <vector>

namespace DGFEM {

class BulkViscosity;
struct MaterialPointKinematics;

// 八节点三维实体单元。一般构形用八点积分，仿射构形等价求积。本构使用一个材料积分点。
// 单元类型、节点与积分点状态由基类持有。
class C3D8R : public Solid3DElement {
public:
    static constexpr int kNumNodes = 8;
    static constexpr int kNumGaussReduced = 1;

    C3D8R(int id, const std::vector<int>& nodeIds);

    ContactFace contactFace(const std::string& label) const override;
    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    std::vector<double> massTerms() const override;
    double getTimeInc() const override;
    double getTimeInc(const Step& step, const TimeControl& clock, double* rawDt = nullptr) const override;
    void getIntForce(const Step& step, TimeControl* clock) const override;
    void getExtForce(const DistributedLoad& load, const std::string& face,
                     double magnitude, bool nlgeom) const override;
    std::optional<std::array<std::array<double, 3>, 3>> globalStress(int point) const override;

protected:
    // 热力耦合砖沿用相同的均匀应变、沙漏投影和体积积分。
    C3D8R(int id, const std::vector<int>& nodes, const char* type);
    static std::array<int,4> faceIds(const std::string& label);
    struct Geometry {
        std::array<std::array<double, 3>, kNumNodes> grad{}; // [节点][空间方向] 的体积平均形函数梯度
        std::array<double, kNumNodes> nodeVol{}; // 各节点形函数的体积积分
        double volume = 0.0; // 所计算构形的单元体积
    };

    void validateForceInputs(const Step& step, const TimeControl* clock) const;
    double stableTimeInc(const BulkViscosity* visc, double dt) const;
    static double volumeRate(const Geometry& geom,
                             const std::array<std::array<double, 3>, kNumNodes>& vel);
    const Material& solidMaterial(const Material* material) const;
    std::array<std::array<double, 3>, kNumNodes> referenceCoordinates() const;
    std::array<std::array<double, 3>, kNumNodes> currentCoordinates(
        const std::array<std::array<double, 3>, kNumNodes>& reference) const;

    static void shapeAt(const std::array<double, 3>& natural,
                        std::array<double, kNumNodes>& values,
                        std::array<std::array<double, 3>, kNumNodes>& derivs);
    static void addGeometryPoint(const std::array<std::array<double, 3>, kNumNodes>& coords,
                                 const std::array<double, 3>& natural, Geometry& geom);
    static Geometry integrateGeometry(const std::array<std::array<double, 3>, kNumNodes>& coords);
    static double gradNorm(const Geometry& geom);
    static double characteristicLength(const Geometry& geom);
    double refDensity(const Material& mat, const Geometry& geom) const;
    double waveSpeed(const Material& material, double density) const;
    std::vector<double> explicitMass(const ElementDofLayout& layout, const Material& material) const;

    static int pressureFace(const DistributedLoad& load, const std::string& face);
    static void addPressurePoint(const std::array<std::array<double, 3>, 4>& coords,
                                 double xi, double eta, double pressure,
                                 std::array<std::array<double, 3>, 4>& forces);

    void midpointMotion(const std::array<std::array<double, 3>, kNumNodes>& current, double dt,
                        std::array<std::array<double, 3>, kNumNodes>& midpoint,
                        std::array<std::array<double, 3>, kNumNodes>& velocity) const;
    static void buildKinematics(const std::array<std::array<double, 3>, kNumNodes>& current,
                                const std::array<std::array<double, 3>, kNumNodes>& velocity,
                                const Geometry& reference, const Geometry& midpoint,
                                MaterialPointKinematics& kin);
    static std::unique_ptr<MaterialPointState> updateMaterialPoint(
        const Material& material, const MaterialPointKinematics& kin,
        const Geometry& current, const MaterialPointState& point);

    static std::array<double, kNumNodes> hourglassMode(
        const std::array<std::array<double, 3>, kNumNodes>& reference, const Geometry& geom, int mode);
    virtual double hourglassStiffness(const Geometry& geom, const Material& material) const;
    virtual double viscLength(const Geometry& geom) const { return characteristicLength(geom); }
    // 纯力学砖沿用瞬时刚度，耦合砖可按增量更新四个模态的历史。
    virtual bool incrementalModes() const { return false; }
    virtual void relaxModes(const MaterialPointKinematics&,
                            std::array<std::array<double,3>,4>&) const {}
    void addHourglassLoads(const std::array<std::array<double, 3>, kNumNodes>& coords,
                           const std::array<std::array<double, 3>, kNumNodes>& motion,
                           const Geometry& geom, double factor, const MaterialPointKinematics& kin,
                           std::array<std::array<double, 3>, kNumNodes>& loads) const;
    static std::array<std::array<double, 3>, kNumNodes> stressLoads(
        const MaterialPointState& point, const Geometry& current);
    double viscousStress(const BulkViscosity* viscosity, const Material& material,
                                const Geometry& midpoint, double density, double trace) const;
    void assembleNodalLoads(const std::array<std::array<double, 3>, kNumNodes>& loads,
                            const Geometry& current, double damping) const;
};

} // namespace DGFEM



