#pragma once

#include "Instance.h"

#include <memory>
#include <string>
#include <vector>

namespace DGFEM {

class Part;

// Assembly：Part 实例的总装（对应 Abaqus *ASSEMBLY，关键字手册 1.15）
//
// *ASSEMBLY, NAME=xxx —— NAME 为必需参数；本身无数据行。
// 配合 *INSTANCE（NAME=实例名, PART=部件名）把 Part 装配进总装：
//   - 每个实例由 Core::Instance 类描述（实例名、源 Part 指针、平移/转动），
//     所有权在本类（instanceStore_ unique_ptr），instances_ 为指针视图；
//   - *NSET/*ELSET 的 instance=xxx 选项即引用该实例名；
//   - 无 PART 选项的 *INSTANCE 允许内嵌几何（节点/单元直接写在
//     实例块内），此时实例本身充当一个 Part。
//
// 所有权关系：Part 在 FemModle::partStore_，Instance 在本类；
// 各类之间一律以指针连接（Part* / Instance*）。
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
    // 创建（或按名字取回）Instance 并绑定源 Part；返回指针供读取器继续
    // 填入 *INSTANCE 数据行（平移/转动）。同名实例重复出现时复用原对象。
    Instance* registerInstance(const std::string& instanceName, Part* part);
    Instance* findInstance(const std::string& instanceName) const;   // 未找到返回 nullptr
    const std::vector<Instance*>& instances() const { return instances_; }

private:
    std::string name_;
    std::vector<Part*> parts_;                              // 参与总装的 Part（保序）
    std::vector<std::unique_ptr<Instance>> instanceStore_;  // 拥有 Instance
    std::vector<Instance*> instances_;                      // 指针视图（保序）
};

} // namespace DGFEM


