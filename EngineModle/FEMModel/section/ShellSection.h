#pragma once

#include "../../Core/Section.h"

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// 壳截面：*SHELL SECTION
//
// 关键字：
//   ELSET              必需，壳单元集合
//   MATERIAL / COMPOSITE  二选一：均质壳给材料名，复合壳给逐层材料
//   NODAL THICKNESS    使用 Node 上的 Abaqus 节点厚度场值
//   OFFSET             参考面相对中面的偏置（厚度比例，默认 0）
//   ORIENTATION        材料方向定义名
//
// 数据行：
//   均质壳：thickness
//   复合壳：thickness, integration points, material, orientation angle, ply name（逐层）
//
// 铺层以指针组织（vector<Layer*>）：所有权由 layerStore_（unique_ptr）持有，
// layers_ 仅为遍历视图——与 FemModle 的 store/view 双容器约定一致。
class ShellSection : public Section {
public:
    enum class IntegrationRule { Simpson, Gauss };

    // 复合壳的铺层：厚度 / 积分点数 / 材料 / 铺层角 / 铺层名
    struct Layer {
        double thickness = 0.0;
        int integrationPoints = 0;
        std::string material;
        double angle = 0.0;
        std::string orientation;
        std::string name;

        Layer() = default;
        Layer(double t, int n, std::string mat, double ang = 0.0, std::string ply = {},
              std::string orientationName = {})
            : thickness(t), integrationPoints(n),
              material(std::move(mat)), angle(ang), orientation(std::move(orientationName)),
              name(std::move(ply)) {}
    };

    // 均质壳：材料 + 厚度
    ShellSection(std::string elsetName, std::string materialName, double thickness);
    // 复合壳：材料在每层数据行中给出
    explicit ShellSection(std::string elsetName, bool composite);

    ShellSection(const ShellSection&) = delete;
    ShellSection& operator=(const ShellSection&) = delete;

    std::string kind() const override { return "SHELL SECTION"; }
    std::unique_ptr<Section> clone() const override;

    const std::string& elsetName() const override { return elsetName_; }
    const std::string& materialName() const override { return materialName_; }
    void setMaterialName(std::string name) { materialName_ = std::move(name); }

    // NODAL THICKNESS 打开时，实际厚度由壳单元按形函数插值，不能只由此标量表示。
    double thickness() const override { return totalThickness(); }
    void setThickness(double t) { thickness_ = t; }
    bool usesNodalThickness() const override { return usesNodalThickness_; }
    void setUsesNodalThickness(bool enabled = true) { usesNodalThickness_ = enabled; }

    bool composite() const override { return composite_; }
    double offset() const override { return offset_; }
    void setOffset(double o) { offset_ = o; }

    int integrationPointsThroughThickness() const override { return integrationPointsThroughThickness_; }
    void setIntegrationPointsThroughThickness(int points);
    IntegrationRule integrationRule() const { return integrationRule_; }
    bool usesSimpsonRule() const override { return integrationRule_ == IntegrationRule::Simpson; }
    void setIntegrationRule(IntegrationRule rule) { integrationRule_ = rule; }
    // Number of through-thickness temperature DOFs required by a thermal shell.
    int temperatureDofCount() const;
    std::optional<int> sectionTemperatureDofCount() const override {
        return temperatureDofCount();
    }

    const std::string& orientation() const { return orientation_; }
    bool hasOrientation() const override { return !orientation_.empty(); }
    void setOrientation(std::string name) { orientation_ = std::move(name); }

    // 铺层指针视图（所有权在 layerStore_，调用方不负责释放）
    const std::vector<Layer*>& layers() const { return layers_; }
    // 复制一份铺层并入 OWNED 存储，返回引用（生命周期同本截面）
    Layer& addLayer(const Layer& layer);
    Layer& addLayer(double thickness, int integrationPoints,
                    std::string material, double angle = 0.0, std::string name = {},
                    std::string orientation = {});
    double totalThickness() const;   // 复合壳为各层厚度之和，均质壳即 thickness_
    // 对 NODAL THICKNESS：将给定的节点插值总厚度按原铺层厚度比例缩放。
    std::vector<double> layerThicknessesForTotal(double totalThickness) const override;

private:
    std::string elsetName_;
    std::string materialName_;
    double thickness_ = 1.0;
    int integrationPointsThroughThickness_ = 5;
    IntegrationRule integrationRule_ = IntegrationRule::Simpson;
    bool composite_ = false;
    bool usesNodalThickness_ = false;
    double offset_ = 0.0;
    std::string orientation_;
    std::vector<std::unique_ptr<Layer>> layerStore_;   // 所有权
    std::vector<Layer*> layers_;                       // 遍历视图（指针组织）
};

} // namespace DGFEM


