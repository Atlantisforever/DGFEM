#pragma once

#include "../../Core/Section.h"

#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// 梁截面：*BEAM SECTION
//
// 关键字（均为必需）：
//   ELSET     梁单元集合
//   MATERIAL  材料名
//   SECTION   截面类型：RECT / CIRC / PIPE / BOX / I / L / HEX /
//             TRAPEZOID / THICK PIPE / ARBITRARY / ELBOW
//
// 数据行：按 SECTION 类型给出截面几何参数，按出现顺序存入扁平 vector：
//   RECT:  {a, b}
//   CIRC:  {r}
//   PIPE:  {r, t}
//   BOX:   {a, b, t1, t2, t3, t4}
//   I:     {l, h, b1, b2, t1, t2, t3}
//   GENERAL/ARBITRARY: {A, I11, I12, I22, J, ...}
class BeamSection : public Section {
public:
    std::unique_ptr<Section> clone() const override { return std::make_unique<BeamSection>(*this); }

    enum class Shape {
        General, Arbitrary, Box, Circ, Hex, I, L,
        Pipe, Rect, ThickPipe, Trapezoid, Elbow
    };

    BeamSection(std::string elsetName, std::string materialName, std::string shape);

    std::string kind() const override { return "BEAM SECTION"; }

    const std::string& elsetName() const override { return elsetName_; }
    const std::string& materialName() const override { return materialName_; }
    void setMaterialName(std::string name) { materialName_ = std::move(name); }

    Shape shape() const { return shape_; }
    const char* shapeName() const;          // 返回规范化的 SECTION 字符串
    void setShape(const std::string& name);

    // ---- 数据行：扁平 vector，按 inp 数据行顺序追加 ----
    void addRow(const std::vector<double>& row);
    void setData(std::vector<double> values);
    const std::vector<double>& data() const { return data_; }

    // 截面第一轴方向余弦（默认 {0,0,-1}，平面梁取值）
    const std::vector<double>& axis() const { return axis_; }
    void setAxis(double a1, double a2, double a3);

private:
    static Shape parseShape(const std::string& name);

    std::string elsetName_;
    std::string materialName_;
    Shape shape_ = Shape::General;
    std::vector<double> data_;
    std::vector<double> axis_{0.0, 0.0, -1.0};
};

} // namespace DGFEM


