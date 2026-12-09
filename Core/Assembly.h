#pragma once

#include "Instance.h"
#include "Section.h"

#include <memory>
#include <string>
#include <vector>

namespace DGFEM {

class Part;

// Assembly：Part 实例的总装（对应 Abaqus *ASSEMBLY，关键字手册 1.15）
//
// *ASSEMBLY, NAME=xxx —— NAME 为必需参数；本身无数据行。
// 配合 *INSTANCE（NAME=实例名, PART=部件名）把 Part 装配进总装：
//   - Instance 记录实例名、计算 Part 和定位变换，
//     所有权在本类（instanceStore_ unique_ptr），instances_ 为指针视图；
//   - *NSET/*ELSET 的 instance=xxx 选项即引用该实例名；
//   - 读取器兼容在实例块内定义网格，网格归入该 Instance 持有的计算 Part。
//
// 所有权关系：Assembly 持有 Instance，Instance 持有计算 Part。
//
// 成员关系（unique_ptr 拥有 + 裸指针回程）：
//   FemModle  -> Assembly  FemModle::assembly_（unique_ptr 拥有）
//   Assembly  -> Instance  instanceStore_（unique_ptr 拥有）/ instances_（遍历视图）
//   Instance  -> Assembly  Instance::assembly_（回程指针，registerInstance 时设置）
//   Instance  -> Part      Instance::part_（unique_ptr，实例独占的计算网格）
//   Part      -> Instance  Part::instance()（非拥有回指）
//   Assembly  -> Section   sectionDeclarations_（模型/Assembly 级截面声明，供各 Part 复制）
//   Assembly  -> SetCollection sets_（Assembly 级集合，成员可跨实例）
//   Assembly  -> Part      geometryPart_（非拥有；直属几何 Part 由 FemModle 持有）
//   实例单元沿 Element::part()、Part::instance()、Instance::assembly() 逐级查询归属。
class Assembly {
public:
    Assembly() = default;
    explicit Assembly(std::string name) : name_(std::move(name)) {}

    // ---- 总装名（*ASSEMBLY, NAME=）----
    const std::string& name() const { return name_; }
    void setName(std::string name) { name_ = std::move(name); }

    // ---- Part 登记（去重，保出现顺序）----
    void registerPart(Part* p);
    Part* findPart(const std::string& name) const;

    // ---- 实例登记（*INSTANCE, NAME=实例名, PART=部件名）----
    // 创建并持有实例，将计算 Part 的独占所有权交给该实例。
    Instance& registerInstance(const std::string& instanceName, std::unique_ptr<Part> part);
    Instance* findInstance(const std::string& instanceName) const;   // 未找到返回 nullptr
    const std::vector<Instance*>& instances() const { return instances_; }
    Section& addSectionDeclaration(std::unique_ptr<Section> section);
    const std::vector<std::unique_ptr<Section>>& sectionDeclarations() const { return sectionDeclarations_; }

    SetCollection& sets() { return sets_; }
    const SetCollection& sets() const { return sets_; }
    Part* geometryPart() const { return geometryPart_; }
    void setGeometryPart(Part* part) { geometryPart_ = part; }

private:
    // 类间联络。模型级和 Assembly 级截面声明由 Assembly 持有，目标 Part 持有绑定到单元的计算副本。
    std::vector<std::unique_ptr<Section>> sectionDeclarations_;
    std::string name_;
    SetCollection sets_;                                   // Assembly 级集合，成员可引用不同 Instance
    Part* geometryPart_ = nullptr;                          // Assembly 直属网格，Part 由 FemModle 持有
    std::vector<Part*> parts_;                              // 非拥有视图，供 findPart() 按名称查已登记网格
    std::vector<std::unique_ptr<Instance>> instanceStore_;  // Assembly 持有的实例，与 Instance::assembly_ 对应
    std::vector<Instance*> instances_;                     // 非拥有视图，按登记顺序遍历实例
};

} // namespace DGFEM


