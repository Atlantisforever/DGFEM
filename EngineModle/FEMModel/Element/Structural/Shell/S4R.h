#pragma once

#include "ShellElement.h"

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace DGFEM {

struct MaterialPointKinematics;

// S4R 四节点减缩积分常规壳，带独立的沙漏控制。
class S4R : public ShellElement {
public:
    static constexpr int kNumNodes = 4;
    static constexpr int kNumGaussReduced = 1;   // S4R：中心 1 点缩减积分
    static constexpr int kNumGaussFull    = 4;   // S4 ：2x2 完全积分


    S4R(int id, const std::vector<int>& nodeIds,
        std::string type = "S4R", bool reduced = true);

    void initializeIntegrationPoints(const Material& material) override;
    std::unique_ptr<Element> makeChild(int id, const std::vector<int>& ids) const override;
    void mapNode(Node& dst, const std::vector<Node*>& src) const override;
    void mapRefine(const Element& parent) override;
    void mapCoarsen(const std::vector<const Element*>& children) override;
    std::vector<double> massTerms() const override;
    double getTimeInc() const override;
    double getTimeInc(const Step& step, const TimeControl& clock, double* rawDt = nullptr) const override;
    void getIntForce(const Step& step, TimeControl* clock) const override;
    void getExtForce(const DistributedLoad& load, const std::string& face,
                     double magnitude, bool nlgeom) const override;
    static std::array<double, kNumNodes> shape(double xi, double eta);
    double characteristicLength(const double* coords) const override;
    std::optional<std::array<std::array<double, 3>, 3>> globalStress(int point) const override;
    // Global directions of the two axes used to store the section point's stresses.
    std::array<std::array<double, 3>, 2> stressBasis(int sectionPoint) const;
    // 当前截面点的对数应变，按应力基底返回 LE11、LE22、工程剪应变 LE12。
    std::array<double,3> sectionLogStrain(int index) const;

    // 面内单点规则。三角形取重心，四边形取自然坐标原点。
    static std::array<double, 2> reducedGaussPoint() { return {centerCoord, centerCoord}; }
    static double reducedGaussWeight() { return 4.0; }

    // 沙漏控制刚度（量纲估计，预留给求解阶段）
    double hourglassStiffness(double youngModulus, double thickness) const;

    // 在分析开始前选择积分型控制。默认保留原刚度算法。
    void enableRelaxHg();
    // 固定网格对照方案，在分析开始前启用中面曲率率和有限角钻转。
    void enableCurvature();
    void enableEdgeSO3() noexcept { edgeSO3_ = true; }
private:
    // 前五项为共转系内两项膜模态、三项指向模态，后五项为松弛支路历史。
    std::unique_ptr<std::array<double,10>> hgState_;
    void relaxModes(const std::array<std::array<double,3>,3>& basis,
                    double ratio, double shapeK, double dtTau, std::array<double,3>& force,
                    std::array<double,3>& dirMode, std::array<double,10>& trial) const;
    std::array<double,2> geomShear() const;
    std::array<std::array<double,3>,2> layerBasis(int index, double& detJ,
                                                std::array<double,3>* logStr = nullptr) const;
    std::array<double,2> mappedShear(const S4R& from) const;
    std::unique_ptr<MaterialPointState> mappedPoint(const S4R& from, int index);
    void checkMap() const;
    const S4R& mapSource(const Element& from) const;
    void commitMap(const std::vector<std::unique_ptr<MaterialPointState>>& points,
                   const std::array<double,2>& shear);
    double rotaryInertiaScale(const std::array<std::array<double, 3>, 2>& refTan,
                              double thickness) const;
    double viscousStableStep(double baseDt, const Step& step, const TimeControl& clock) const;

    std::array<std::array<double, kNumNodes>, 2> naturalGradients(
        double xi = centerCoord, double eta = centerCoord) const;
    // 每个积分点按 [ξ, η, 权重] 存储。
    const std::vector<std::array<double, 3>>& surfaceRule() const;
    // 各单元可以独立替换剪切插值和对应的虚功回装。
    // 单位四元数取同一半球后归一化求和，即 SO(3) 短弧中点。
    // 同时返回相对转轴乘 tan(θ/4)，用于中点转动的精确一阶变分。
    bool edgeSO3_ = false; // 可选完整转动插值，默认保留仅使用两端厚度指向的边插值
    void edgeFrames(
        const std::array<std::array<double,3>,4>& curDirs,
        const std::array<std::array<double,3>,4>& dirs,
        const std::array<std::array<double,3>,4>& rot,
        std::array<std::array<double,3>,4>& initial,
        std::array<std::array<double,3>,4>& mid,
        std::array<std::array<double,3>,4>& bias) const;
    std::array<double, 2> shearAtCenter(
        const std::array<std::array<double, 3>, kNumNodes>& coordinates,
        const std::array<std::array<double, 3>, kNumNodes>& midDirs,
        const std::array<double, 3>& jacobian) const;
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> transverseShearLoads(
        const std::array<std::array<double, 3>, kNumNodes>& reference,
        const std::array<std::array<double, 3>, kNumNodes>& refDirs,
        const std::array<std::array<double, 3>, kNumNodes>& coordinates,
        const std::array<std::array<double, 3>, kNumNodes>& midDirs,
        const std::array<std::array<double,3>,4>& bias,
        const std::array<double, 3>& jacobian,
        const std::array<double, 2>& shear,
        double stiffness) const;

    static constexpr double centerCoord = 0.0;
    // 壳单元集中质量积分，按单元局部自由度顺序返回质量和惯量。
    std::vector<double> explicitMass(const ElementDofLayout& layout, const Material* material) const;
    // 生成平均曲率率的节点算子，并返回乘过面积的旋转黏性系数。
    double rotaryVisc(const Step& step, const TimeControl& clock, const Material& material,
                      std::array<std::array<double, 6>, kNumNodes>& mode) const;

    void addRotaryDamping(const Step& step, const TimeControl& clock, const Material& material) const;

    void validateForceInputs(const Step& step, const TimeControl* clock) const;
    const Material& shellMaterial(const Material* material) const;
    std::array<std::array<double, 3>, kNumNodes> referenceCoordinates() const;
    std::array<std::array<double, 3>, kNumNodes> currentCoordinates(
        const std::array<std::array<double, 3>, kNumNodes>& reference) const;
    std::array<std::array<double, 3>, kNumNodes> nodalRotations() const;
    std::array<std::array<double, 3>, kNumNodes> referenceDirectors(
        const std::array<std::array<double, 3>, kNumNodes>& coordinates) const;
    static std::array<std::array<double, 3>, kNumNodes> currentDirectors(
        const std::array<std::array<double, 3>, kNumNodes>& reference,
        const std::array<std::array<double, 3>, kNumNodes>& rotations);
    void validateDirectorOrientation(
        const std::array<double, 3>& center,
        const std::array<double, 3>& normal, double areaRatio, const TimeControl& clock) const;
    static std::array<double, 3> rotate(
        const std::array<double, 3>& value,
        const std::array<double, 3>& rotation);
    static std::array<double, 3> interpolate(
        const std::array<std::array<double, 3>, kNumNodes>& values,
        const std::array<double, kNumNodes>& weights);
    // 形函数自然导数和切向量按 ξ、η 排列。
    static std::array<std::array<double, 3>, 2> tangentsOf(
        const std::array<std::array<double, 3>, kNumNodes>& coordinates,
        const std::array<std::array<double, kNumNodes>, 2>& derivatives);
    // 局部基按第一单位切向、第二单位切向、单位法向排列。
    static std::array<std::array<double, 3>, 3> tangentBasis(
        const std::array<std::array<double, 3>, 2>& tangents);
    // 上三角 Jacobian 存放 ξ 对第一切向基和 η 对两条切向基的投影。
    static std::array<double, 3> tangentJacobian(
        const std::array<std::array<double, 3>, 2>& tangents,
        const std::array<std::array<double, 3>, 3>& basis);
    static std::array<std::array<double, kNumNodes>, 2> cartesianGradients(
        const std::array<std::array<double, kNumNodes>, 2>& derivatives,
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
    // 从半步速度恢复步初构形。节点转动按空间增量左乘，逆更新用负转角。
    void previousShell(
        const std::array<std::array<double,3>,4>& coords,
        const std::array<std::array<double,3>,4>& dirs,
        const std::array<std::array<double,4>,2>& derivs, double dt,
        std::array<std::array<std::array<double,3>,2>,2>& oldShell,
        std::array<double,3>& oldDir) const;
    // 标架的列为正交基矢。返回 Log(Q0ᵀ Q1) 的轴向量，采用 SO(3) 最短弧。
    // 接近 π 时用对称部分恢复主轴，避免除以接近零的 sin θ。
    static std::array<double,3> frameTurn(
        const std::array<std::array<double,3>,3>& prev,
        const std::array<std::array<double,3>,3>& next);
    // 取随动标架内的三条协变基。前两条为层面切向，第三条为壳厚指向。
    static std::array<std::array<double,3>,3> localLayer(
        const std::array<double,3>& jac, const std::array<double,3>& dir,
        const std::array<std::array<double,3>,3>& basis);
    // source 在局部标架为上三角矩阵。按列解 grad * source = target。
    static std::array<std::array<double,3>,3> layerGradient(
        const std::array<std::array<double,3>,3>& source,
        const std::array<std::array<double,3>,3>& target);
    // 标架沿 Q(s)=Q0 Exp(s Log(Q0ᵀQ1)) 转动，只有局部构形在两端之间线性插值。
    // 物理速度梯度 L = Qᵀ Q̇ + Ḣ H⁻¹（随动分量）。自旋只进入反对称部分。
    static void layerRate(MaterialPointKinematics& kin,
        const std::array<std::array<double,3>,3>& ref,
        const std::array<std::array<double,3>,3>& start,
        const std::array<std::array<double,3>,3>& end,
        const std::array<double,3>& spin, const std::array<double,3>& bend);
    static std::array<double,3> advancePoint(
        const Material& mat, MaterialPointState& state, MaterialPointKinematics& kin,
        const std::array<std::array<double,3>,3>& ref,
        const std::array<std::array<double,3>,3>& start,
        const std::array<std::array<double,3>,3>& end,
        const std::array<double,3>& spin, const std::array<double,3>& bend);
    bool curvRate_ = false;
    // 四条边已提交的中点厚度方向，零向量表示尚未推进。
    std::unique_ptr<std::array<std::array<double,3>,4>> edgeHist_;
    void advanceEdges(double dt,
        const std::array<std::array<double,3>,4>& dirs,
        std::array<std::array<double,3>,4>& initial,
        std::array<std::array<double,3>,4>& current) const;
    std::array<double,3> curvatureRate(
        const std::array<std::array<double,3>,2>& start,
        const std::array<std::array<double,3>,2>& end) const;
    double thicknessStretch(const Material& mat) const;
    static double deformedPointThickness(
        const MaterialPointState& point,
        const Material& material,
        const std::array<double, 3>& stress,
        double thickness);
    // 节点载荷按 [类别][节点][全局分量] 存放。类别 0 是力，1 是力矩。
    static void addSectionPointLoads(
        const std::array<double, 3>& stress,
        const std::array<std::array<double, kNumNodes>, 2>& gradient,
        const std::array<std::array<double, 3>, 3>& basis,
        const std::array<std::array<double, 3>, kNumNodes>& directors,
        double volume,
        double height,
        std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& loads);
    double integrateSection(
        const Material& material,
        const std::array<std::array<std::array<double, 3>, 2>, 2>& reference,
        const std::array<std::array<double, 3>, kNumNodes>& current,
        const std::array<double, 3>& normal,
        const std::array<std::array<double, 3>, kNumNodes>& directors,
        const std::array<std::array<double, 3>, 2>& secDirs,
        double referenceThickness,
        MaterialPointKinematics& kin,
        std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& loads,
        std::vector<std::unique_ptr<MaterialPointState>>& trials) const;

    static double shearModulus(const Material& material);
    double membraneHg(double area, const std::array<std::array<double, kNumNodes>, 2>& grad) const;
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> hourglassLoads(
        const std::array<std::array<double, 3>, kNumNodes>& reference,
        const std::array<std::array<double, 3>, kNumNodes>& current,
        const std::array<std::array<double, 3>, kNumNodes>& refDirs,
        const std::array<std::array<double, 3>, kNumNodes>& directors,
        const std::array<std::array<double, 3>, 3>& referenceBasis,
        const std::array<std::array<double, 3>, 3>& currentBasis,
        const std::array<std::array<double, kNumNodes>, 2>& referenceGradient,
        const std::array<std::array<double, kNumNodes>, 2>& curGrad,
        double scale,
        double area,
        double thickness, double dtTau, std::array<double,10>& trial) const;
    std::array<std::array<std::array<double, 3>, kNumNodes>, 2> drillingLoads(
        const std::array<std::array<double, 3>, kNumNodes>& rotations,
        const std::array<std::array<double, 3>, 3>& referenceBasis,
        const std::array<std::array<double, 3>, kNumNodes>& coords,
        const std::array<std::array<double, kNumNodes>, 2>& refGrad,
        double scale) const;
    void assembleNodalLoads(
        const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& section,
        const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& shear,
        const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& hourglass,
        const std::array<std::array<std::array<double, 3>, kNumNodes>, 2>& drilling) const;
};

} // namespace DGFEM


