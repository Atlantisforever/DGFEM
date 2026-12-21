#pragma once

#include "ShellElement.h"

#include <array>
#include <string>
#include <vector>

namespace DGFEM {

struct MaterialPointKinematics;

// 有限应变常规壳单元共享实现。模板参数是面内节点数，与实际拓扑一致。
template<int Nodes>
class FiniteStrainShell : public ShellElement {
public:
    static constexpr int kNumNodes = Nodes;
    static constexpr int kNumGaussReduced = 1;   // S4R：中心 1 点缩减积分
    static constexpr int kNumGaussFull    = 4;   // S4 ：2x2 完全积分


    // ---- 行为接口（数据均继承自顶层基类）----
    double characteristicLength(const double* coords) const override;
    std::optional<std::array<std::array<double, 3>, 3>> globalStress(int point) const override;
    // Global directions of the two axes used to store the section point's stresses.
    std::array<std::array<double, 3>, 2> stressBasis(int sectionPoint) const;

    // 面内单点规则。三角形取重心，四边形取自然坐标原点。
    static std::array<double, 2> reducedGaussPoint() { return {centerCoord, centerCoord}; }
    static double reducedGaussWeight() { return Nodes == 3 ? 0.5 : 4.0; }

    // 沙漏控制刚度（量纲估计，预留给求解阶段）
    double hourglassStiffness(double youngModulus, double thickness) const;

protected:
    FiniteStrainShell(int id, const std::vector<int>& nodeIds, std::string type, bool reduced);
    // 公共装配算子，由各具体单元选择需要调用的算法。
    void initializeSectionPoints(const Material& material);
    void assembleLumpedMass() const;
    void integratePressure(const DistributedLoad& load, const std::string& face,
                           double magnitude, bool nlgeom) const;
    double undampedStableStep() const;
    double viscousStableStep(double baseDt, const Step& step, const TimeControl& clock) const;
    void integrateForces(const Step& step, TimeControl* clock, bool useHourglass) const;

    virtual std::array<double, Nodes> shapeValues(double xi, double eta) const = 0;
    virtual std::array<std::array<double, Nodes>, 2> naturalGradients(
        double xi = centerCoord, double eta = centerCoord) const = 0;
    // 每个积分点按 [ξ, η, 权重] 存储。
    virtual const std::vector<std::array<double, 3>>& surfaceRule() const = 0;
    // 各单元可以独立替换剪切插值和对应的虚功回装。
    virtual std::array<double, 2> shearAtCenter(
        const std::array<std::array<double, 3>, Nodes>& coordinates,
        const std::array<std::array<double, 3>, Nodes>& directors,
        const std::array<double, 3>& jacobian) const;
    virtual std::array<std::array<std::array<double, 3>, Nodes>, 2> transverseShearLoads(
        const std::array<std::array<double, 3>, Nodes>& coordinates,
        const std::array<std::array<double, 3>, Nodes>& directors,
        const std::array<double, 3>& jacobian,
        const std::array<double, 2>& shear,
        double stiffness) const;

private:
    static constexpr double centerCoord = Nodes == 3 ? 1.0 / 3.0 : 0.0;
    // 壳单元集中质量积分，按单元局部自由度顺序返回质量和惯量。
    std::vector<double> explicitMass(const ElementDofLayout& layout, const Material* material) const;
    // 生成平均曲率率的节点算子，并返回乘过面积的旋转黏性系数。
    double rotaryVisc(const Step& step, const TimeControl& clock, const Material& material,
                      std::array<std::array<double, 6>, Nodes>& mode) const;
    void addRotaryDamping(const Step& step, const TimeControl& clock, const Material& material) const;

    void validateForceInputs(const Step& step, const TimeControl* clock) const;
    const Material& shellMaterial(const Material* material) const;
    std::array<std::array<double, 3>, Nodes> referenceCoordinates() const;
    std::array<std::array<double, 3>, Nodes> currentCoordinates(
        const std::array<std::array<double, 3>, Nodes>& reference) const;
    std::array<std::array<double, 3>, Nodes> nodalRotations() const;
    std::array<std::array<double, 3>, Nodes> referenceDirectors(
        const std::array<std::array<double, 3>, Nodes>& coordinates) const;
    static std::array<std::array<double, 3>, Nodes> currentDirectors(
        const std::array<std::array<double, 3>, Nodes>& reference,
        const std::array<std::array<double, 3>, Nodes>& rotations);
    static void validateDirectorOrientation(
        const std::array<double, 3>& center,
        const std::array<double, 3>& normal);
    static std::array<double, 3> rotate(
        const std::array<double, 3>& value,
        const std::array<double, 3>& rotation);
    static std::array<double, 3> interpolate(
        const std::array<std::array<double, 3>, Nodes>& values,
        const std::array<double, Nodes>& weights);
    // 形函数自然导数和切向量按 ξ、η 排列。
    static std::array<std::array<double, 3>, 2> tangentsOf(
        const std::array<std::array<double, 3>, Nodes>& coordinates,
        const std::array<std::array<double, Nodes>, 2>& derivatives);
    // 局部基按第一单位切向、第二单位切向、单位法向排列。
    static std::array<std::array<double, 3>, 3> tangentBasis(
        const std::array<std::array<double, 3>, 2>& tangents);
    // 上三角 Jacobian 存放 ξ 对第一切向基和 η 对两条切向基的投影。
    static std::array<double, 3> tangentJacobian(
        const std::array<std::array<double, 3>, 2>& tangents,
        const std::array<std::array<double, 3>, 3>& basis);
    static std::array<std::array<double, Nodes>, 2> cartesianGradients(
        const std::array<std::array<double, Nodes>, 2>& derivatives,
        const std::array<double, 3>& jacobian);

    static std::vector<std::array<double, 2>> thicknessRule(const Section& sec);
    static double sectionHeight(const MaterialPointState& point, double thickness, double offset);
    // shell[0] 是中面切向量，shell[1] 是厚度方向向量的自然导数。
    static std::array<std::array<double, 3>, 2> layerTangents(
        const std::array<std::array<std::array<double, 3>, 2>, 2>& shell,
        double height);
    static std::array<double, 3> surfaceLogStrain(
        const std::array<double, 3>& reference,
        const std::array<double, 3>& current);
    // 参考层面到当前层面极分解的面内旋转，分量相对各自正交切向基。
    static double planePolarAngle(const std::array<double, 3>& reference,
                                   const std::array<double, 3>& current);
    // 由节点平动和角速度构造半步的层面映射及其时间导数。
    void sectionMotion(
        const std::array<std::array<double, 3>, Nodes>& coords,
        const std::array<std::array<double, 3>, Nodes>& directors,
        const std::array<std::array<double, Nodes>, 2>& derivs,
        double dt,
        std::array<std::array<std::array<double, 3>, 2>, 2>& midShell,
        std::array<std::array<std::array<double, 3>, 2>, 2>& velShell,
        std::array<std::array<double, 3>, 2>& midMotion) const;
    // 以 ξ、η 和参考厚度坐标的三条协变基建立映射，并投影到指定的正交基。
    static std::array<std::array<double, 3>, 3> layerGradient(
        const std::array<std::array<double, 3>, 3>& source,
        const std::array<std::array<double, 3>, 3>& target,
        const std::array<std::array<double, 3>, 3>& srcBasis,
        const std::array<std::array<double, 3>, 3>& dstBasis);
    static double deformedPointThickness(
        const MaterialPointState& point,
        const Material& material,
        const std::array<double, 3>& stress,
        double thickness);
    // 节点载荷按 [类别][节点][全局分量] 存放。类别 0 是力，1 是力矩。
    static void addSectionPointLoads(
        const std::array<double, 3>& stress,
        const std::array<std::array<double, Nodes>, 2>& gradient,
        const std::array<std::array<double, 3>, 3>& basis,
        const std::array<std::array<double, 3>, Nodes>& directors,
        double volume,
        double height,
        std::array<std::array<std::array<double, 3>, Nodes>, 2>& loads);
    double integrateSection(
        const Material& material,
        const std::array<std::array<std::array<double, 3>, 2>, 2>& reference,
        const std::array<std::array<double, 3>, Nodes>& current,
        const std::array<double, 3>& normal,
        const std::array<std::array<double, 3>, Nodes>& directors,
        const std::array<std::array<double, 3>, 2>& secDirs,
        double referenceThickness,
        MaterialPointKinematics& kin,
        std::array<std::array<std::array<double, 3>, Nodes>, 2>& loads,
        std::vector<std::unique_ptr<MaterialPointState>>& trials) const;

    static double shearModulus(const Material& material);
    static std::array<std::array<double, 3>, 2> triangleShearWeights(
        const std::array<double, 3>& jacobian);
    std::array<std::array<std::array<double, 3>, Nodes>, 2> hourglassLoads(
        const std::array<std::array<double, 3>, Nodes>& reference,
        const std::array<std::array<double, 3>, Nodes>& current,
        const std::array<std::array<double, 3>, Nodes>& refDirs,
        const std::array<std::array<double, 3>, Nodes>& directors,
        const std::array<std::array<double, 3>, 3>& referenceBasis,
        const std::array<std::array<double, 3>, 3>& currentBasis,
        const std::array<std::array<double, Nodes>, 2>& referenceGradient,
        double scale,
        double area,
        double thickness) const;
    static std::array<std::array<std::array<double, 3>, Nodes>, 2> drillingLoads(
        const std::array<std::array<double, 3>, Nodes>& rotations,
        const std::array<std::array<double, 3>, 3>& referenceBasis,
        const std::array<std::array<double, 3>, 3>& currentBasis,
        const std::array<std::array<double, Nodes>, 2>& currentGradient,
        double scale);
    void assembleNodalLoads(
        const std::array<std::array<std::array<double, 3>, Nodes>, 2>& section,
        const std::array<std::array<std::array<double, 3>, Nodes>, 2>& shear,
        const std::array<std::array<std::array<double, 3>, Nodes>, 2>& hourglass,
        const std::array<std::array<std::array<double, 3>, Nodes>, 2>& drilling) const;
};

} // namespace DGFEM


