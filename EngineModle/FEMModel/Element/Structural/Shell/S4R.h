#pragma once

#include "ShellElement.h"

#include <array>
#include <string>
#include <vector>

namespace DGFEM {

class ShellSection;

// 四节点四边形壳单元 S4R
// Abaqus: 4-node doubly curved shell, reduced integration (R),
//         hourglass control, finite membrane strains.
//
// 关键点：
//   - "R" = Reduced integration：仅 1 个高斯点，位于中面中心 (xi,eta)=(0,0)，
//     权重 4.0；配合沙漏控制抑制零能沙漏模式。这是 S4R 与 S4(2x2 全积分)
//     的本质区别，也是之前 GenericElement 兜底算错的地方（曾给 4 个高斯点）。
//   - 中面维度 2、类别 Shell、VTK_QUAD(9)；节点坐标可为任意 3D 曲面。
//   - 特征长度使用 ShellElement::surfaceArea()，质量按中面 2x2 积分集中到节点。
//   - 工厂将 Abaqus S4R 映射到本类；Abaqus S4 由独立的 S4 类承载。
//
// 无数据成员：类型描述（维度/类别/VTK/积分点数/缩减标志）经构造函数存入顶层基类。
class S4R : public ShellElement {
public:
    static constexpr int kNumNodes        = 4;
    static constexpr int kNumGaussReduced = 1;   // S4R：中心 1 点缩减积分
    static constexpr int kNumGaussFull    = 4;   // S4 ：2x2 完全积分

    S4R(int id, const std::vector<int>& nodeIds,
        std::string type = "S4R", bool reduced = true);

    // ---- 行为接口（数据均继承自顶层基类）----
    void initializeIntegrationPoints(const Material& mat) override;
    double characteristicLength(const double* coords) const override;
    std::vector<double> explicitMass(const ElementDofLayout& layout, const Material* material) const override;
    double getTimeInc() const override;
    void getIntForce(const Step& step, TimeControl* clock) const override;
    // Global directions of the two axes used to store the section point's stresses.
    std::array<std::array<double, 3>, 2> stressBasis(int sectionPoint) const;

    // ---- S4R 专属（纯行为/常量，无数据成员）----
    static std::array<double, 2> reducedGaussPoint() { return {{0.0, 0.0}}; }
    static double reducedGaussWeight() { return 4.0; }

    // 沙漏控制刚度（量纲估计，预留给求解阶段）
    double hourglassStiffness(double youngModulus, double thickness) const;

    // 双线性形函数，节点序 1:(-1,-1) 2:(1,-1) 3:(1,1) 4:(-1,1)
    static std::array<double, kNumNodes> shape(double xi, double eta);

private:
    using Vec = std::array<double, 3>;
    using NodalVectors = std::array<Vec, kNumNodes>;
    using NodalScalars = std::array<double, kNumNodes>;
    using Plane = std::array<double, 2>;
    using ShapeGradients = std::array<NodalScalars, 2>; // [方向][节点]
    using Tangents = std::array<Vec, 2>;
    using Basis = std::array<Vec, 3>;
    using Jacobian = std::array<double, 3>; // 局部切平面上三角 Jacobian 的非零项
    using ShellTangents = std::array<Tangents, 2>;
    using NodalLoads = std::array<NodalVectors, 2>; // [力或力矩][节点][全局分量]

    enum Parameter { Xi, Eta };
    enum Axis { X, Y, Normal };
    enum JacobianEntry { DxiX, DetaX, DetaY };
    enum TangentField { Midsurface, Director };
    enum LoadKind { Force, Moment };

    void validateForceInputs(const Step& step, const TimeControl* clock) const;
    const Material& shellMaterial(const Material* material) const;
    NodalVectors referenceCoordinates() const;
    NodalVectors currentCoordinates(const NodalVectors& reference) const;
    NodalVectors nodalRotations() const;
    static NodalVectors referenceDirectors(const NodalVectors& coordinates);
    static NodalVectors currentDirectors(const NodalVectors& reference, const NodalVectors& rotations);
    static void validateDirectorOrientation(const NodalVectors& directors, const Vec& normal);
    static Vec rotate(const Vec& value, const Vec& rotation);
    static Vec interpolate(const NodalVectors& values, const NodalScalars& weights);
    static ShapeGradients naturalGradients(double xi = 0., double eta = 0.);
    static Tangents tangentsOf(const NodalVectors& coordinates, const ShapeGradients& derivatives);
    static Basis tangentBasis(const Tangents& tangents);
    static Jacobian tangentJacobian(const Tangents& tangents, const Basis& basis);
    static ShapeGradients cartesianGradients(const ShapeGradients& derivatives, const Jacobian& jacobian);

    static std::vector<Plane> thicknessRule(const ShellSection& section);
    static double sectionHeight(const MaterialPointState& point, double thickness, double offset);
    static Tangents layerTangents(const ShellTangents& shell, double height);
    static Vec surfaceLogStrain(const Jacobian& reference, const Jacobian& current);
    static double deformedPointThickness(const MaterialPointState& point, const Material& material,
                                         const Vec& stress, double thickness);
    static void addSectionPointLoads(const Vec& stress, const ShapeGradients& gradient, const Basis& basis,
                                     const NodalVectors& directors, double volume, double height,
                                     NodalLoads& loads);
    double integrateSection(const Material& material, const ShellTangents& reference,
                            const ShellTangents& current, const Vec& normal, const NodalVectors& directors,
                            double referenceThickness, NodalLoads& loads) const;

    static double shearModulus(const Material& material);
    static Plane shearAtCenter(const NodalVectors& coordinates, const NodalVectors& directors,
                               const Jacobian& jacobian);
    static NodalLoads transverseShearLoads(const NodalVectors& coordinates, const NodalVectors& directors,
                                          const Jacobian& jacobian, const Plane& shear, double stiffness);
    NodalLoads hourglassLoads(const NodalVectors& reference, const NodalVectors& current,
                             const NodalVectors& directors, const Basis& referenceBasis,
                             const Basis& currentBasis, const ShapeGradients& referenceGradient,
                             double scale, double area, double thickness) const;
    static NodalLoads drillingLoads(const NodalVectors& rotations, const Basis& referenceBasis,
                                   const Basis& currentBasis, const ShapeGradients& currentGradient,
                                   double scale);
    void assembleNodalLoads(const NodalLoads& section, const NodalLoads& shear,
                            const NodalLoads& hourglass, const NodalLoads& drilling) const;
};

} // namespace DGFEM


