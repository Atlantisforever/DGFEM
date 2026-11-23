#pragma once

#include "../EngineModle/FEMModel/tool/set/Sets.h"

#include <array>
#include <memory>
#include <string>

namespace DGFEM {

class Part;
class Node;
class Element;
class Assembly;

// Instance (Abaqus Keywords Reference Guide 2016, "*INSTANCE", ch09abk19):
// one named occurrence of a Part inside the Assembly.
//
// Keyword line: *INSTANCE, NAME=<instance name>, PART=<part name>
//   - With PART=  : the instance references an existing Part (geometry lives
//                   in the *PART block) and data lines give its placement.
//   - Without PART: nodes/elements are embedded directly in the instance
//                   block; the reader then creates a Part that carries the
//                   instance name and this Instance points to it.
//
// Placement data lines supported by the reader, in this order:
//   line 1: dx, dy, dz                    translation of the instance
//   line 2: a1, a2, a3, b1, b2, b3, t     rotate about the line through points
//                                         a and b, by angle t (degrees)
//
// Abaqus applies the translation BEFORE the rotation, i.e.
//   x' = R * (x + translation - a) + a.
//
// Each Instance owns its assembled Part.
// Each occurrence has its own mesh and original INP label namespace.
//
// 成员关系（unique_ptr 拥有 + 裸指针回程）：
//   Assembly -> Instance  Assembly::instanceStore_（unique_ptr 拥有）/ instances_（遍历视图）
//   Instance -> Part      part_（unique_ptr：本实例独占的计算网格，节点/单元/截面各自独立）
//   Instance -> Assembly  assembly_（回程指针，由 Assembly::registerInstance 设置）
//   Part     -> Instance  Part::instance_（回程指针；源定义 Part 与直属几何为空）
//   Instance -> SetCollection sets_（实例级集合，查询时优先于计算 Part 继承的同名集合）
//   Instance -> Node/Element  findNode()/findElement() 按原始 INP 标签查本实例的计算 Part
//   计算期归属链：Element::part() -> Part::instance() -> Instance -> Assembly
//   原始标签：sourcePartName_ + Node::externalId() 让源 Part 释放后仍可做限定查询。
class Instance {
public:
    Instance(std::string name, std::unique_ptr<Part> part);
    ~Instance();

    // ---- Identity: *INSTANCE, NAME= ----
    const std::string& name() const { return name_; }

    // ---- Owned calculation Part and source label ----
    Part* part() const { return part_.get(); }
    const Assembly* assembly() const { return assembly_; }
    const std::string& sourcePartName() const { return sourcePartName_; }
    void setSourcePartName(std::string name) { sourcePartName_ = std::move(name); }
    Node* findNode(int inputId) const;
    Element* findElement(int inputId) const;
    const NodeSet* findNodeSet(const std::string& name) const;
    const ElementSet* findElementSet(const std::string& name) const;
    SetCollection& sets() { return sets_; }
    const SetCollection& sets() const { return sets_; }

    // ---- Translation (data line 1: dx, dy, dz) ----
    const std::array<double, 3>& translation() const { return translation_; }
    void setTranslation(double dx, double dy, double dz);
    bool hasTranslation() const { return hasTranslation_; }

    // ---- Rotation (data line 2: point a, axis b, angle in degrees) ----
    const std::array<double, 3>& rotationPoint() const { return rotationPoint_; }
    const std::array<double, 3>& rotationAxis() const { return rotationAxis_; }
    double rotationAngle() const { return rotationAngle_; }   // degrees
    void setRotation(const double point[3], const double axis[3], double angleDeg);
    bool hasRotation() const { return hasRotation_; }
    void applyPlacement();

    // Human-readable placement description for logs and the model summary,
    // e.g. "t=(0,3,0) R(90deg @ (0,3,0) axis (0,3,1))"; "identity" if none.
    std::string placementSummary() const;

private:
    friend class Assembly;
    friend class FemModle;
    void placeNode(Node& node) const;
    std::string name_;

    // 类间联络。Assembly 登记时设置回指，Instance 构造时同步设置 Part::instance_。
    const Assembly* assembly_ = nullptr; // 非拥有回指，定位本实例所属总装
    std::unique_ptr<Part> part_;         // 持有本实例的计算网格，按原始 INP 标签查询其节点和单元
    std::string sourcePartName_;         // 保留源 Part 名以供限定查询，源 Part 释放后仍可使用
    SetCollection sets_;                // 实例定义的集合，查询时优先于计算 Part 继承的同名集合

    std::array<double, 3> translation_ = {0.0, 0.0, 0.0};
    bool hasTranslation_ = false;

    std::array<double, 3> rotationPoint_ = {0.0, 0.0, 0.0};
    std::array<double, 3> rotationAxis_  = {0.0, 0.0, 0.0};
    double rotationAngle_ = 0.0;                  // degrees
    std::array<std::array<double, 3>, 3> rotationMatrix_{};
    // 是否在 *INSTANCE 定位数据中设置了旋转；placeNode() 据此决定是否应用旋转矩阵。
    bool hasRotation_ = false;
    // 实例平移/旋转是否已应用到节点；防止重复变换，也用于定位后立即变换新加节点。
    bool placementApplied_ = false;

};

} // namespace DGFEM


