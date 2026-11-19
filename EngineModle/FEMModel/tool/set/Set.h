#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;
class Part;
class Assembly;
class Instance;
class Step;

// 集合基类：Abaqus *NSET / *ELSET 的公共部分
//   名称 + id 列表 + 去重加入 / 查询 / 遍历
// 派生类（NodeSet / ElementSet）只标明集合类别，不重复存储与操作。
class Set {
public:
    enum class Scope { Model, Part, Assembly, Instance, Step };
    Set() = default;
    explicit Set(std::string name) : name_(std::move(name)) {}
    virtual ~Set() = default;

    const std::string& name() const { return name_; }
    void setName(std::string name) { name_ = std::move(name); }

    void add(int id);
    bool contains(int id) const;
    const std::vector<int>& ids() const { return ids_; }
    std::size_t size() const { return ids_.size(); }
    bool empty() const { return ids_.empty(); }

    // 集合类别标识：NSET / ELSET
    virtual const char* kind() const { return "SET"; }

    // 非拥有归属指针。实际对象由 FemModle/Assembly/Step 持有。
    const void* owner() const { return owner_; }
    Scope scope() const { return scope_; }
    const std::string& ownerName() const { return ownerName_; }
    void setOwner(const void* owner, Scope scope, std::string name = {}) {
        owner_ = owner; scope_ = scope; ownerName_ = std::move(name);
    }

protected:
    std::string name_;
    std::vector<int> ids_;
    const void* owner_ = nullptr;
    Scope scope_ = Scope::Model;
    std::string ownerName_;
};

} // namespace DGFEM


