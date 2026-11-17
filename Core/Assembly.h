#pragma once

#include <string>
#include <unordered_map>
#include <vector>

namespace DGFEM {

class Part;

// Assembly：Part 实例的总装（对应 Abaqus *ASSEMBLY，关键字手册 1.15）
//
// *ASSEMBLY, NAME=xxx —— NAME 为必需参数；本身无数据行。
// 配合 *INSTANCE（NAME=实例名, PART=部件名）把 Part 装配进总装：
//   - 实例名 -> 源 Part 的映射登记在 instances_（*NSET/*ELSET 的
//     instance=xxx 选项即引用该实例名）
//   - 无 PART 选项的 *INSTANCE 允许内嵌几何（节点/单元直接写在
//     实例块内），此时实例本身充当一个 Part
//
// 所有权在 FemModle::partStore_，Assembly 只登记指针：
//   parts_     参与总装的 Part 集合
//   instances_ 实例名 -> Part 映射（保序由 parts_ 体现，此处 O(1) 查找）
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
    void registerInstance(const std::string& instanceName, Part* part);
    Part* findInstance(const std::string& instanceName) const;   // 未找到返回 nullptr
    const std::unordered_map<std::string, Part*>& instances() const { return instances_; }

private:
    std::string name_;
    std::vector<Part*> parts_;                            // 参与总装的 Part（保序）
    std::unordered_map<std::string, Part*> instances_;    // 实例名 -> 源 Part
};

} // namespace DGFEM
